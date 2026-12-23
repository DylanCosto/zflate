//! Levels 2 to 9 for inputs up to [`SMALL_INPUT_MAX`] bytes: a lazy parse with matches from hash
//! chains, but in this module's parent's chunks, each of which may be all literals instead.
//!
//! In a long read's bases and qualities, many matches are chance: four or five bytes that cost as
//! much as their literals, and dilute the block's codes with lengths. An ordinary parser takes
//! them, since it can't tell before it has the codes. Here each chunk's symbols are counted with
//! the matches and without them, and it is written as whichever is smaller
//! ([`Fast::choose`]); again under the block's own codes, once the blocks are known
//! ([`Fast::reconsider`]). The blocks are joined from chunks, so they can begin where a read's
//! bases end and its qualities start.
//!
//! With [`Effort::guess`], chunks that look better as literals are not searched at all, which is
//! most of the time that long reads take.
//!
//! Only CPUs with AVX2 use this: elsewhere it is slower than the ordinary parsers. The portable
//! code, for the tests, gives the same output.

use super::super::{
    block::BlockCoder,
    matchfinder::{Chains, Match},
    parse::{SearchParams, bsr32, calculate_min_match_len, clamp_lens, recalculate_min_match_len},
};
use super::{blocks::*, *};
use crate::deflate::tables::{LENGTH_EXTRA_BITS, OFFSET_EXTRA_BITS};

/// How a level looks for blocks and literals.
#[derive(Clone, Copy, Debug)]
pub(in super::super) struct Effort {
    /// Don't search the chunks that level 1 would write as literals.
    pub(in super::super) guess: bool,
    /// Find the cheapest blocks, rather than join chunks from left to right.
    pub(in super::super) best_blocks: bool,
}

/// The bits a symbol without a codeword is taken to cost: more than most that have one.
const UNUSED_SYM_BITS: i32 = 13;

/// The chunks that [`Fast::looks_like_long_reads`] looks at.
const LOOKED_AT: usize = 4;

impl Fast {
    /// Whether any of the input's first chunks looks better as literals, as many in long reads
    /// do, and hardly any in other data. Without them, [`Effort::guess`] saves no time.
    pub(in super::super) fn looks_like_long_reads(&mut self, data: &[u8]) -> bool {
        let data = &data[..data.len().min(LOOKED_AT * CHUNK)];
        if has_avx2() {
            // SAFETY: the CPU has the features.
            return unsafe { self.guess_avx2(data) };
        }
        self.guess::<false>(data)
    }

    #[target_feature(enable = "avx2,bmi1,bmi2,lzcnt,popcnt")]
    fn guess_avx2(&mut self, data: &[u8]) -> bool {
        self.guess::<true>(data)
    }

    /// Guesses which chunks are better as literals, and returns whether any is.
    #[inline(always)]
    fn guess<const AVX2: bool>(&mut self, data: &[u8]) -> bool {
        self.find::<AVX2>(data);
        self.mark_literals::<AVX2>(data.len());
        let chunks = &self.chunks[..data.len().div_ceil(CHUNK)];
        chunks.iter().any(|chunk| chunk.literal)
    }

    /// Compresses `data`, of 1 to [`SMALL_INPUT_MAX`] bytes, with matches from `chains`: looking
    /// one position ahead for a better one, or two with `LAZY2`. Without `FIND3`, matches are at
    /// least 4 bytes long.
    pub(in super::super) fn compress_searched<
        const LAZY2: bool,
        const FIND3: bool,
        const N: usize,
    >(
        &mut self,
        chains: &mut Chains<N>,
        params: SearchParams,
        effort: Effort,
        coder: &mut BlockCoder,
        data: &[u8],
        w: &mut BitWriter<'_>,
    ) {
        if has_avx2() {
            // SAFETY: the CPU has the features.
            unsafe {
                self.searched_avx2::<LAZY2, FIND3, N>(chains, params, effort, coder, data, w);
            }
            return;
        }
        self.searched_with::<false, LAZY2, FIND3, N>(chains, params, effort, coder, data, w);
    }

    #[target_feature(enable = "avx2,bmi1,bmi2,lzcnt,popcnt")]
    fn searched_avx2<const LAZY2: bool, const FIND3: bool, const N: usize>(
        &mut self,
        chains: &mut Chains<N>,
        params: SearchParams,
        effort: Effort,
        coder: &mut BlockCoder,
        data: &[u8],
        w: &mut BitWriter<'_>,
    ) {
        self.searched_with::<true, LAZY2, FIND3, N>(chains, params, effort, coder, data, w);
    }

    /// With `AVX2`, called only where the CPU has [`has_avx2`]'s features.
    #[inline(always)]
    fn searched_with<const AVX2: bool, const LAZY2: bool, const FIND3: bool, const N: usize>(
        &mut self,
        chains: &mut Chains<N>,
        params: SearchParams,
        effort: Effort,
        coder: &mut BlockCoder,
        data: &[u8],
        w: &mut BitWriter<'_>,
    ) {
        assert!((1..=SMALL_INPUT_MAX).contains(&data.len()));
        if effort.guess {
            self.guess::<AVX2>(data);
        }
        self.search::<LAZY2, FIND3, N>(chains, params, effort, data);
        let num_chunks = data.len().div_ceil(CHUNK);
        if !effort.guess {
            for i in 0..num_chunks {
                self.choose(i, data);
            }
        }

        let ends = self.plan_blocks(num_chunks, effort.best_blocks);
        self.write_blocks(&ends, coder, data, w, Self::reconsider);
    }

    /// Parses and counts the chunks: with [`Effort::guess`], those not marked as literals.
    #[inline(always)]
    fn search<const LAZY2: bool, const FIND3: bool, const N: usize>(
        &mut self,
        chains: &mut Chains<N>,
        params: SearchParams,
        effort: Effort,
        data: &[u8],
    ) {
        let depth = params.max_search_depth.max(MIN_LEN_DEPTH);
        let num_chunks = data.len().div_ceil(CHUNK);
        let mut hashes = chains.reset::<true, FIND3>(data);
        let mut pos = 0;
        let mut literals = [0; NUM_LITERALS];
        // Where the searched chunks that this one follows start.
        let mut run = 0;
        for i in 0..num_chunks {
            let is_literal = |chunk: &Chunk| effort.guess && chunk.literal;
            if is_literal(&self.chunks[i]) {
                let bytes = &data[pos..pos + CHUNK];
                count_literals(bytes, &mut self.counts[i]);
                let chunk = &mut self.chunks[i];
                (chunk.begin, chunk.bytes, chunk.open) = (pos, CHUNK, false);
                // The hashes are out of date after a parse up to its limit, or a `skip` near the
                // end.
                hashes = Chains::<N>::hashes_at::<FIND3>(data, pos);
                chains.skip::<true, FIND3>(&mut hashes, data, pos, CHUNK);
                pos += CHUNK;
                hashes = Chains::<N>::hashes_at::<FIND3>(data, pos);
                run = pos;
                continue;
            }
            // Matches may go on into the next chunks, up to one that is all literals.
            let mut limit = i + 1;
            while limit < num_chunks && !is_literal(&self.chunks[limit]) {
                limit += 1;
            }
            let limit = (limit * CHUNK).min(data.len());
            let min_len = if pos == run {
                literals = [0; NUM_LITERALS];
                calculate_min_match_len(&data[pos..limit], depth)
            } else {
                recalculate_min_match_len(&literals, depth)
            };
            let chunk = &mut self.chunks[i];
            let begin = pos;
            let end = ((i + 1) * CHUNK).min(data.len());
            let min_len = min_len.max(if FIND3 {
                MIN_MATCH_LEN
            } else {
                MIN_MATCH_LEN + 1
            });
            parse_chunk::<LAZY2, FIND3, N>(
                chains,
                &mut hashes,
                params,
                min_len,
                data,
                &mut pos,
                end,
                limit,
                chunk,
            );
            (chunk.begin, chunk.bytes, chunk.open) = (begin, pos - begin, false);
            chunk.literal = false;
            count_tokens(
                &chunk.tokens[..chunk.len],
                &chunk.slots,
                &mut self.counts[i],
            );
            for (sum, &n) in literals.iter_mut().zip(&self.counts[i]) {
                *sum += n;
            }
        }
    }

    /// Makes chunk `i` all literals if that looks smaller, by the entropies of its symbols alone.
    #[inline(always)]
    fn choose(&mut self, i: usize, data: &[u8]) {
        let chunk = &mut self.chunks[i];
        if chunk.len == chunk.bytes {
            return;
        }
        let (with, without) = (&mut self.counts[i], &mut self.others[i]);
        let (litlen, offset) = with.split_at(NUM_LITLEN_SYMS);
        let bits = entropy(litlen) + entropy(offset) + extra_bits(with);
        // A literal takes at least one bit.
        if bits <= chunk.bytes as f32 {
            return;
        }
        chunk.open = true;
        count_literals(&data[chunk.begin..][..chunk.bytes], without);
        if entropy(&without[..NUM_LITERALS]) < bits {
            chunk.literal = true;
            std::mem::swap(with, without);
        }
    }

    /// Chooses again between literals and matches for the chunks of a block, by the codes that
    /// their choices so far give it. `counts` are the block's.
    #[inline(always)]
    fn reconsider(
        &mut self,
        coder: &mut BlockCoder,
        block: std::ops::Range<usize>,
        counts: &mut Counts,
    ) {
        if block.len() == 1 || !self.chunks[block.clone()].iter().any(|chunk| chunk.open) {
            return;
        }
        set_freqs(coder, counts);
        coder.freqs.litlen[END_OF_BLOCK] += 1;
        coder.make_codes();
        let (litlen, offset) = coder.lens();
        let mut bits = [0; NUM_LITLEN_SYMS + NUM_OFFSET_SYMS];
        for ((bits, &len), &extra) in bits
            .iter_mut()
            .zip(litlen.iter().chain(offset))
            .zip(&EXTRA_BITS)
        {
            let len = i32::from(len);
            *bits = if len == 0 { UNUSED_SYM_BITS } else { len } + extra as i32;
        }
        for i in block {
            let chunk = &mut self.chunks[i];
            if !chunk.open {
                continue;
            }
            let (now, other) = (&mut self.counts[i], &mut self.others[i]);
            let saved: i32 = now
                .iter()
                .zip(&*other)
                .zip(&bits)
                .map(|((&now, &other), &bits)| (now as i32 - other as i32) * bits)
                .sum();
            if saved > 0 {
                for ((sum, &now), &other) in counts.iter_mut().zip(&*now).zip(&*other) {
                    *sum = *sum + other - now;
                }
                std::mem::swap(now, other);
                chunk.literal = !chunk.literal;
            }
        }
    }
}

/// The depth that the shortest match is chosen for, at least: see the same in
/// [`compress_lazy`](super::super::parse::compress_lazy).
const MIN_LEN_DEPTH: u32 = 10;

/// The extra bits that follow each symbol, in the order of [`Counts`].
static EXTRA_BITS: [u32; NUM_LITLEN_SYMS + NUM_OFFSET_SYMS] = {
    let mut bits = [0; NUM_LITLEN_SYMS + NUM_OFFSET_SYMS];
    let mut i = 0;
    while i < LENGTH_EXTRA_BITS.len() {
        bits[FIRST_LEN_SYM + i] = LENGTH_EXTRA_BITS[i] as u32;
        i += 1;
    }
    let mut i = 0;
    while i < OFFSET_EXTRA_BITS.len() {
        bits[NUM_LITLEN_SYMS + i] = OFFSET_EXTRA_BITS[i] as u32;
        i += 1;
    }
    bits
};

#[inline(always)]
fn extra_bits(counts: &Counts) -> f32 {
    let bits: u32 = counts.iter().zip(&EXTRA_BITS).map(|(n, b)| n * b).sum();
    bits as i32 as f32
}

/// Parses `data` from `at` to `end` as [`compress_lazy`](super::super::parse::compress_lazy)
/// does. The last match may go on past `end`, up to `limit`.
#[expect(clippy::too_many_arguments, reason = "the parser's state")]
#[inline(always)]
fn parse_chunk<const LAZY2: bool, const FIND3: bool, const N: usize>(
    chains: &mut Chains<N>,
    hashes: &mut [usize; 2],
    params: SearchParams,
    min_len: u32,
    data: &[u8],
    at: &mut usize,
    end: usize,
    limit: usize,
    chunk: &mut Chunk,
) {
    let depth = params.max_search_depth;
    let mut pos = *at;
    let mut max_len = MAX_MATCH_LEN;
    let mut nice_len = params.nice_match_length.min(max_len);
    let mut len = 0;
    chunk.slots.fill(0);
    // A token is for one byte or more, of which there are at most `CHUNK` before `end`.
    let mut push = |token: Token| {
        chunk.tokens[len & (CHUNK - 1)] = token;
        len += 1;
    };
    macro_rules! push_match {
        ($found:expr) => {{
            let found: Match = $found;
            let (slot, extra) = slot_and_extra(found.offset as usize);
            push(
                (found.len + TOKEN_LEN_BASE)
                    | slot << TOKEN_SLOT_SHIFT
                    | extra << TOKEN_EXTRA_SHIFT,
            );
            chunk.slots[(slot & 31) as usize] += 1;
        }};
    }
    while pos < end {
        clamp_lens(&mut max_len, &mut nice_len, limit - pos);
        let mut cur = chains.longest_match::<true, FIND3>(
            hashes,
            data,
            pos,
            min_len - 1,
            max_len,
            nice_len,
            depth,
        );
        if cur.len < min_len || (FIND3 && cur.len == MIN_MATCH_LEN && cur.offset > 8192) {
            push(LITERAL | u32::from(data[pos]));
            pos += 1;
            continue;
        }
        // Where `cur` starts.
        let mut start = pos;
        pos += 1;
        // A match that starts at `end` would be the next chunk's.
        while cur.len < nice_len && pos < end {
            clamp_lens(&mut max_len, &mut nice_len, limit - pos);
            let next = chains.longest_match::<true, FIND3>(
                hashes,
                data,
                pos,
                cur.len - 1,
                max_len,
                nice_len,
                params.lookahead_depth,
            );
            pos += 1;
            if next.len >= cur.len && better_by(next, cur) > 2 {
                push(LITERAL | u32::from(data[start]));
                (cur, start) = (next, start + 1);
                continue;
            }
            if LAZY2 && pos < end {
                clamp_lens(&mut max_len, &mut nice_len, limit - pos);
                let next = chains.longest_match::<true, FIND3>(
                    hashes,
                    data,
                    pos,
                    cur.len - 1,
                    max_len,
                    nice_len,
                    params.lookahead_depth >> 1,
                );
                pos += 1;
                if next.len >= cur.len && better_by(next, cur) > 6 {
                    push(LITERAL | u32::from(data[start]));
                    push(LITERAL | u32::from(data[start + 1]));
                    (cur, start) = (next, start + 2);
                    continue;
                }
            }
            break;
        }
        push_match!(cur);
        // The positions up to `pos` are in the chains. Now the rest of the match.
        let match_end = start + cur.len as usize;
        if match_end > pos {
            chains.skip_match::<true, FIND3>(hashes, data, pos, match_end - pos, cur.offset, depth);
            pos = match_end;
        }
    }
    chunk.len = len;
    *at = pos;
}

/// How good a match is against one with the same start: about four times the literals it saves,
/// less the bits its offset takes more.
#[inline(always)]
fn better_by(next: Match, cur: Match) -> i32 {
    4 * (next.len - cur.len) as i32 + bsr32(cur.offset) - bsr32(next.offset)
}

#[cfg(test)]
mod tests {
    use super::{super::tests::*, *};
    use crate::deflate::matchfinder::{DeepChains, HashChains};

    fn check<const LAZY2: bool, const FIND3: bool, const N: usize>(
        chains: &mut Chains<N>,
        fast: &mut Fast,
        depth: u32,
        effort: Effort,
        data: &[u8],
        what: &str,
    ) {
        let params = SearchParams {
            max_search_depth: depth,
            nice_match_length: 4 * depth,
            lookahead_depth: depth / 2,
        };
        let mut outs = [(); 2].map(|()| vec![0; crate::deflate_compress_bound(data.len())]);
        let [a, b] = &mut outs;
        let (mut a, mut b) = (BitWriter::new(a), BitWriter::new(b));
        let coder = &mut BlockCoder::new();
        fast.compress_searched::<LAZY2, FIND3, N>(chains, params, effort, coder, data, &mut a);
        fast.searched_with::<false, LAZY2, FIND3, N>(chains, params, effort, coder, data, &mut b);
        let lens = [a, b].map(|w| w.finish().expect("room"));
        assert_eq!(lens[0], lens[1], "{what}");
        assert!(outs[0] == outs[1], "{what}");
        let mut back = vec![0; data.len()];
        let inflated =
            crate::Decompressor::new().deflate_decompress(&outs[0][..lens[0]], &mut back);
        assert_eq!(inflated, Ok(data.len()), "{what}");
        assert!(back == data, "{what}");
    }

    /// Every kind of parse and of effort gives a stream of the input, the same with AVX2 and
    /// without.
    #[test]
    fn streams_decode_and_portable_code_agrees() {
        let mut random = random();
        let mut fast = Fast::try_new().expect("memory");
        let mut hash = HashChains::try_new().expect("memory");
        let mut deep = DeepChains::try_new().expect("memory");
        for round in 0..60 {
            let mut data = copies_and_runs(&mut random, [30, 5000][round % 2]);
            if round % 10 == 0 {
                // Up to a few chunks, and around their ends.
                data.truncate([1, 5, 2047, 2048, 2049, 6150][round / 10]);
            }
            for (guess, best_blocks) in [(false, false), (true, false), (false, true)] {
                let effort = Effort { guess, best_blocks };
                let what = format!("round {round}, {} bytes, {effort:?}", data.len());
                check::<false, false, _>(&mut hash, &mut fast, 8, effort, &data, &what);
                check::<false, false, _>(&mut deep, &mut fast, 16, effort, &data, &what);
                check::<false, true, _>(&mut deep, &mut fast, 16, effort, &data, &what);
                check::<true, true, _>(&mut deep, &mut fast, 30, effort, &data, &what);
            }
        }
    }

    /// Reads whose bases are random and whose qualities are not much better come out smaller than
    /// from the ordinary parsers, which take matches of chance.
    #[test]
    fn long_reads_are_smaller() {
        if !has_avx2() {
            return;
        }
        let mut random = random();
        let mut data: Vec<u8> = Vec::new();
        while data.len() < SMALL_INPUT_MAX {
            let len = 4000 + random(8000);
            data.extend((0..len / 2).map(|_| [0x11, 0x12, 0x14, 0x18][random(4)] << random(4)));
            data.extend((0..len).map(|_| [40, 40, 40, 30, 25, 20, 12, 3][random(8)]));
        }
        data.truncate(SMALL_INPUT_MAX);
        let mut out = vec![0; crate::deflate_compress_bound(data.len())];
        for level in 2..=9 {
            let mut c = crate::deflate::Deflater::try_new(level).expect("memory");
            let small = c.compress(&data, &mut out).expect("room");
            c.searched = None;
            let ordinary = c.compress(&data, &mut out).expect("room");
            assert!(
                small < ordinary,
                "level {level}: {small} against {ordinary}"
            );
        }
    }
}
