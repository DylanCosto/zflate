//! Level 1 for inputs of up to [`SMALL_INPUT_MAX`] bytes that look like variants.
//!
//! VCF and BCF compress 10 to 40 times, so nearly everything is in matches, many of them long, and
//! literals are few. The passes of this module's parent look at every position; this parser only
//! at those where a match may start, and at a few inside each match. A hash bucket keeps its latest
//! two positions, in one word, and both are compared.
//!
//! The portable and the AVX2 code give the same output.

use std::hint::select_unpredictable;

use super::super::block::BlockCoder;
use super::*;

/// The hash table's index bits. The table is cleared for every input.
const ORDER: u32 = 12;
/// The positions entered in the table for a match, besides its start, counted back from its end.
/// Without the first, a large cohort's VCF is up to 13% larger: a genotype and its tab take four
/// bytes, so this is the position like the one after the match.
const INSERTED: [usize; 3] = [4, 3, 1];
/// A match this long is taken without a look at the next position.
const LONG_ENOUGH: usize = 16;
/// The bytes compared before a loop is needed.
const WORD: usize = 32;
const MAX_LEN: usize = MAX_MATCH_LEN as usize;

impl Fast {
    /// Compresses `data`, of 1 to [`SMALL_INPUT_MAX`] bytes.
    pub(in super::super) fn compress_quick(
        &mut self,
        coder: &mut BlockCoder,
        data: &[u8],
        w: &mut BitWriter<'_>,
    ) {
        #[cfg(target_arch = "x86_64")]
        if has_avx2() {
            // SAFETY: the CPU has the features.
            unsafe { self.quick_avx2(coder, data, w) };
            return;
        }
        self.quick_with::<false>(coder, data, w);
    }

    #[cfg(target_arch = "x86_64")]
    #[target_feature(enable = "avx2,bmi1,bmi2,lzcnt,popcnt")]
    fn quick_avx2(&mut self, coder: &mut BlockCoder, data: &[u8], w: &mut BitWriter<'_>) {
        self.quick_with::<true>(coder, data, w);
    }

    /// With `AVX2`, called only where the CPU has [`has_avx2`]'s features.
    #[inline(always)]
    fn quick_with<const AVX2: bool>(
        &mut self,
        coder: &mut BlockCoder,
        data: &[u8],
        w: &mut BitWriter<'_>,
    ) {
        assert!((1..=SMALL_INPUT_MAX).contains(&data.len()));
        self.quick_parse::<AVX2>(data);
        let num_chunks = data.len().div_ceil(CHUNK);
        for (chunk, counts) in self.chunks[..num_chunks].iter().zip(&mut *self.counts) {
            count_tokens(&chunk.tokens[..chunk.len], &chunk.slots, counts);
        }
        let ends = self.plan_blocks(num_chunks, false);
        self.write_blocks(&ends, coder, data, w, |_, _, _, _| {});
    }

    /// Parses `data` into the chunks. A chunk's last match may go on into the next ones.
    #[inline(always)]
    fn quick_parse<const AVX2: bool>(&mut self, data: &[u8]) {
        let len = data.len();
        let input: &mut [u8; PADDED] = &mut self.input;
        input[..len].copy_from_slice(data);
        input[len..][..PADDING].fill(0);
        let input = &*input;
        // Each entry has the latest position with its hash, and the one before in its upper half.
        // An empty one has position 0 twice, which is compared as any other.
        let table: &mut [u32; 1 << ORDER] = self.table.first_chunk_mut().expect("larger");
        table.fill(0);
        // Enters `pos`, and returns the two positions that were there.
        let mut enter = |pos: usize| -> [usize; 2] {
            let entry = &mut table[hash(input, pos)];
            let old = *entry;
            *entry = old << 16 | pos as u32;
            [old as usize & 0xffff, old as usize >> 16]
        };

        // Nothing comes before the first byte.
        let mut pos = 1;
        for (i, chunk) in self.chunks[..len.div_ceil(CHUNK)].iter_mut().enumerate() {
            let end = ((i + 1) * CHUNK).min(len);
            let mut num_tokens = 0;
            // A token is for one byte or more, of which there are at most `CHUNK` before `end`.
            let tokens = &mut chunk.tokens;
            let mut push = |token: Token| {
                tokens[num_tokens & (CHUNK - 1)] = token;
                num_tokens += 1;
            };
            chunk.begin = pos;
            if i == 0 {
                push(LITERAL | u32::from(input[0]));
                chunk.begin = 0;
            }
            chunk.slots.fill(0);
            while pos < end {
                let (mut length, mut from) = longest::<AVX2>(input, len, pos, enter(pos));
                if length < SHORTEST {
                    push(LITERAL | u32::from(input[pos]));
                    pos += 1;
                    continue;
                }
                if length < LONG_ENOUGH && pos + 1 < end {
                    let next = longest::<AVX2>(input, len, pos + 1, enter(pos + 1));
                    if next.0 > length {
                        push(LITERAL | u32::from(input[pos]));
                        pos += 1;
                        (length, from) = next;
                    }
                }
                if length > len - pos {
                    // It went on into the padding.
                    crate::cold_path();
                    length = len - pos;
                    if length < SHORTEST {
                        for &byte in &input[pos..len] {
                            push(LITERAL | u32::from(byte));
                        }
                        pos = len;
                        break;
                    }
                }
                let (slot, extra) = slot_and_extra(pos - from);
                push(
                    (length as u32 + TOKEN_LEN_BASE)
                        | slot << TOKEN_SLOT_SHIFT
                        | extra << TOKEN_EXTRA_SHIFT,
                );
                chunk.slots[(slot & 31) as usize] += 1;
                pos += length;
                for back in INSERTED {
                    enter(pos - back);
                }
            }
            chunk.len = num_tokens;
            chunk.bytes = pos - chunk.begin;
            chunk.literal = false;
        }
    }
}

/// The table's index for the five bytes at `pos`.
#[inline(always)]
fn hash(input: &[u8; PADDED], pos: usize) -> usize {
    let word = u64::from_le_bytes(
        *input[pos & SMALL_INPUT_MAX..]
            .first_chunk()
            .expect("padded"),
    );
    ((word << 24).wrapping_mul(0x9e37_79b1_85eb_ca87) >> (64 - ORDER)) as usize
}

/// The length and the position of the longest match for `pos` at one of two positions before it,
/// the first of them if both are as long. One too far back has length 0. A match may go on into
/// the zeros after the input's `len` bytes.
#[inline(always)]
fn longest<const AVX2: bool>(
    input: &[u8; PADDED],
    len: usize,
    pos: usize,
    [a, b]: [usize; 2],
) -> (usize, usize) {
    let start = |from: usize| {
        let length = common_start::<AVX2>(input, pos, from);
        // Late in the input, about as often one as the other.
        select_unpredictable(pos - from > WINDOW_SIZE, 0, length)
    };
    let (len_a, len_b) = (start(a), start(b));
    let (mut length, mut from) = if len_b > len_a {
        (len_b, b)
    } else {
        (len_a, a)
    };
    if length == WORD {
        // Up to the input's end, and no further.
        let limit = MAX_LEN.min(len - pos);
        let whole = |from: usize| {
            let mut length = WORD;
            while length < limit {
                let more = common_start::<AVX2>(input, pos + length, from + length);
                if more < WORD {
                    return MAX_LEN.min(length + more);
                }
                length += WORD;
            }
            MAX_LEN.min(length)
        };
        length = whole(from);
        if len_a == WORD && len_b == WORD && length < limit {
            let other = whole(b);
            if other > length {
                (length, from) = (other, b);
            }
        }
    }
    (length, from)
}

/// How many bytes at `a` and `b` agree, up to [`WORD`].
#[inline(always)]
fn common_start<const AVX2: bool>(input: &[u8; PADDED], a: usize, b: usize) -> usize {
    let a: &[u8; WORD] = input[a & SMALL_INPUT_MAX..].first_chunk().expect("padded");
    let b: &[u8; WORD] = input[b & SMALL_INPUT_MAX..].first_chunk().expect("padded");
    #[cfg(target_arch = "x86_64")]
    if AVX2 {
        // SAFETY: the caller's: the CPU has AVX2.
        return unsafe { x86::equal_bytes(a, b) }.trailing_ones() as usize;
    }
    for (i, (a, b)) in a
        .as_chunks::<8>()
        .0
        .iter()
        .zip(b.as_chunks::<8>().0)
        .enumerate()
    {
        let x = u64::from_le_bytes(*a) ^ u64::from_le_bytes(*b);
        if x != 0 {
            return 8 * i + (x.trailing_zeros() / 8) as usize;
        }
    }
    WORD
}

#[cfg(test)]
mod tests {
    use super::{super::tests::*, *};

    /// Streams of the input, the same with AVX2 and without: for copies and runs, for lengths
    /// around a chunk's and the longest, and for a cohort's records.
    #[test]
    fn streams_decode_and_portable_code_agrees() {
        let mut random = random();
        let mut fast = Fast::try_new().expect("memory");
        let mut decompressor = crate::Decompressor::new();
        for round in 0..300 {
            let mut data = if round % 3 == 0 {
                let mut data = Vec::new();
                while data.len() < SMALL_INPUT_MAX {
                    data.extend(format!("chr1\t{}\t.\tA\tG", random(1 << 20)).bytes());
                    for _ in 0..random(800) {
                        data.extend([b"\t0|0", b"\t0|0", b"\t0|1"][random(3)]);
                    }
                }
                data
            } else {
                copies_and_runs(&mut random, [30, 5000][round % 2])
            };
            let lens = [
                1, 2, 3, 4, 5, 31, 32, 33, 258, 2047, 2048, 2049, 2300, 65_534, 65_535,
            ];
            data.truncate(match round {
                0..60 => lens[round % lens.len()],
                _ => 1 + random(SMALL_INPUT_MAX),
            });
            let mut outs = [(); 2].map(|()| vec![0; crate::deflate_compress_bound(data.len())]);
            let [a, b] = &mut outs;
            let (mut a, mut b) = (BitWriter::new(a), BitWriter::new(b));
            fast.compress_quick(&mut BlockCoder::new(), &data, &mut a);
            fast.quick_with::<false>(&mut BlockCoder::new(), &data, &mut b);
            let lens = [a, b].map(|w| w.finish().expect("room"));
            assert_eq!(lens[0], lens[1], "round {round}");
            assert!(outs[0] == outs[1], "round {round}");
            let mut back = vec![0; data.len()];
            let inflated = decompressor.deflate_decompress(&outs[0][..lens[0]], &mut back);
            assert_eq!(inflated, Ok(data.len()), "round {round}");
            assert!(back == data, "round {round}");
        }
    }
}
