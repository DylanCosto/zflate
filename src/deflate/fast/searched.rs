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
    block::{BlockCoder, Body},
    matchfinder::{Chains, Match},
    parse::{SearchParams, bsr32, calculate_min_match_len, clamp_lens, recalculate_min_match_len},
};
use super::*;
use crate::deflate::tables::{LENGTH_EXTRA_BITS, OFFSET_EXTRA_BITS};

/// How a level looks for blocks and literals.
#[derive(Clone, Copy, Debug)]
pub(in super::super) struct Effort {
    /// Don't search the chunks that level 1 would write as literals.
    pub(in super::super) guess: bool,
    /// Find the cheapest blocks, rather than join chunks from left to right.
    pub(in super::super) best_blocks: bool,
}

/// What a separate block must save over joining its neighbour, in bits, as [`SPLIT_COST`]. These
/// levels have more time to build codes.
const SEARCHED_SPLIT_COST: f32 = 400.0;

/// A block's header, in bits: so much, and more for each symbol in its codes.
const HEADER_COST: f32 = 200.0;
const USED_SYM_COST: f32 = 3.5;

/// The bits a symbol without a codeword is taken to cost: more than most that have one.
const UNUSED_SYM_BITS: i32 = 13;

/// The chunks that [`Fast::looks_like_long_reads`] looks at.
const LOOKED_AT: usize = 4;

/// The symbols between two places where [`best_blocks`] may end a block, at least, with
/// [`Effort::best_blocks`] and without; and the most such places where a level without looks for
/// them too: in data that compresses well, [`joined_blocks`] hardly ever sees enough difference
/// between two chunks.
const EDGE_SYMS: usize = 256;
const QUICK_EDGE_SYMS: usize = 512;
const FEW_EDGES: usize = 12;

/// [`best_blocks`] looks no further for a block's end once it costs this many bits more than the
/// best so far.
const HOPELESS: f32 = 1000.0;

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

        let mut ends = [0; NUM_CHUNKS];
        // `compress_bound` allows one stored block's header for this many bytes.
        let most = data.len().div_ceil(MIN_BLOCK_LENGTH);
        let counts = &self.counts[..num_chunks];
        let edge_syms = if effort.best_blocks {
            EDGE_SYMS
        } else {
            QUICK_EDGE_SYMS
        };
        let mut edges = [false; NUM_CHUNKS];
        let (mut num_edges, mut syms) = (0, 0);
        for (edge, chunk) in edges.iter_mut().zip(&self.chunks[..num_chunks]) {
            syms += if chunk.literal {
                chunk.bytes
            } else {
                chunk.len
            };
            *edge = syms >= edge_syms;
            if *edge {
                (syms, num_edges) = (0, num_edges + 1);
            }
        }
        if num_edges > FEW_EDGES && !effort.best_blocks
            || best_blocks(counts, &edges, &mut ends) > most
        {
            joined_blocks(counts, most, &mut ends);
        }
        let mut start = 0;
        while start < num_chunks {
            let next = ends[start];
            let is_last = next == num_chunks;
            let mut counts = self.counts[start];
            for more in &self.counts[start + 1..next] {
                add(&mut counts, more);
            }
            self.reconsider(coder, start..next, &mut counts);
            set_freqs(coder, &counts);
            let end = if is_last {
                data.len()
            } else {
                self.chunks[next].begin
            };
            let block = &data[self.chunks[start].begin..end];
            coder.finish_block(w, block, Body::Chunks(&self.chunks[start..next]), is_last);
            if w.overflowed() {
                return;
            }
            start = next;
        }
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

#[inline(always)]
fn add(counts: &mut Counts, more: &Counts) {
    for (sum, &n) in counts.iter_mut().zip(more) {
        *sum += n;
    }
}

fn set_freqs(coder: &mut BlockCoder, counts: &Counts) {
    let (litlen, offset) = counts.split_at(NUM_LITLEN_SYMS);
    coder.freqs.litlen.copy_from_slice(litlen);
    coder.freqs.offset.copy_from_slice(offset);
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

/// Joins neighbouring chunks from left to right, into at most `most` blocks. `ends[start]` is
/// where the block from `start` ends.
#[inline(always)]
fn joined_blocks(counts: &[Counts], most: usize, ends: &mut [usize; NUM_CHUNKS]) {
    let mut start = 0;
    let mut blocks = 1;
    let mut sum = counts[0];
    for (i, more) in counts.iter().enumerate().skip(1) {
        if blocks < most && divergence(&sum, more) > SEARCHED_SPLIT_COST {
            ends[start] = i;
            start = i;
            blocks += 1;
            sum = *more;
        } else {
            add(&mut sum, more);
        }
    }
    ends[start] = counts.len();
}

/// The cheapest blocks by the entropies of their symbols, as [`joined_blocks`], and how many.
/// Each start's best end is found from those of the starts after it. A block may end after the
/// chunks marked in `edges`, and the last.
#[inline(always)]
fn best_blocks(
    counts: &[Counts],
    edges: &[bool; NUM_CHUNKS],
    ends: &mut [usize; NUM_CHUNKS],
) -> usize {
    // From each chunk to the end: the bits, and the number of blocks.
    let mut costs = [(0.0, 0); NUM_CHUNKS + 1];
    for start in (0..counts.len()).rev() {
        if start > 0 && !edges[start - 1] {
            continue;
        }
        let mut best = (f32::INFINITY, 0);
        let mut sum = [0; NUM_LITLEN_SYMS + NUM_OFFSET_SYMS];
        for (i, more) in counts.iter().enumerate().skip(start) {
            add(&mut sum, more);
            if i + 1 < counts.len() && !edges[i] {
                continue;
            }
            let (rest, blocks) = costs[i + 1];
            let used = sum.iter().map(|&n| u32::from(n > 0)).sum::<u32>();
            let bits = entropy(&sum[..NUM_LITLEN_SYMS])
                + entropy(&sum[NUM_LITLEN_SYMS..])
                + HEADER_COST
                + USED_SYM_COST * used as i32 as f32
                + rest;
            if bits < best.0 {
                best = (bits, blocks + 1);
                ends[start] = i + 1;
            } else if bits > best.0 + HOPELESS {
                break;
            }
        }
        costs[start] = best;
    }
    costs[0].1
}

/// About the bits that symbols with these counts take, with a codeword each of at least one bit.
#[inline(always)]
fn entropy(counts: &[u32]) -> f32 {
    // In lanes, so that the additions' order, and so the result, is the same however this is
    // compiled.
    let mut sums = [0f32; 16];
    let (mut totals, mut mosts) = ([0; 16], [0; 16]);
    for counts in counts.as_chunks::<16>().0 {
        for (i, &n) in counts.iter().enumerate() {
            sums[i] += n_log_n(n);
            totals[i] += n;
            mosts[i] = mosts[i].max(n);
        }
    }
    let sum: f32 = sums.iter().sum();
    let total: u32 = totals.iter().sum();
    let most = mosts.into_iter().max().unwrap_or(0);
    if 2 * most > total {
        // One bit for the most frequent symbol, and one before each of the others' codewords.
        total as i32 as f32 + n_log_n(total - most) + n_log_n(most) - sum
    } else {
        n_log_n(total) - sum
    }
}

/// `n` times its logarithm to base 2, to within `n / 10,000`. Only operations that give the same
/// result everywhere, and that the compiler can vectorize.
#[inline(always)]
fn n_log_n(n: u32) -> f32 {
    let n = n as i32 as f32;
    let bits = n.to_bits() as i32;
    let exponent = ((bits >> 23) - 127) as f32;
    let m = f32::from_bits((bits & 0x7f_ffff | 0x3f80_0000) as u32);
    // A fit to log2 between 1 and 2.
    let log =
        (((-0.081_615_98 * m + 0.645_142_4) * m - 2.120_675) * m + 4.070_091) * m - 2.512_854_6;
    n * (exponent + log)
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

    #[test]
    fn logarithms() {
        for n in (0..70_000).chain([1 << 20, (1 << 20) + 12_345]) {
            let exact = if n == 0 {
                0.0
            } else {
                f64::from(n) * f64::from(n).log2()
            };
            let error = (f64::from(n_log_n(n)) - exact).abs();
            assert!(error <= f64::from(n) / 10_000.0 + 0.1, "{n}: {error}");
        }
    }

    #[test]
    fn entropies() {
        let mut counts = [0; 16];
        assert_eq!(entropy(&counts), 0.0);
        // One symbol takes a bit each time.
        counts[3] = 1000;
        assert!((entropy(&counts) - 1000.0).abs() < 1.0);
        counts[7] = 10;
        assert!((entropy(&counts) - 1010.0).abs() < 1.0);
        // Four alike take two.
        let counts: [u32; 16] = std::array::from_fn(|i| if i < 4 { 500 } else { 0 });
        assert!((entropy(&counts) - 4000.0).abs() < 1.0);
    }
}
