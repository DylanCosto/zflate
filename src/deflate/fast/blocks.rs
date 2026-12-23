//! Blocks of chunks, for the parsers in this module's parent that count each chunk's symbols: where
//! they end, by the entropies of their symbols, and writing them.

use std::ops::Range;

use super::super::block::{BlockCoder, Body};
use super::*;

/// What a separate block must save over joining its neighbour, in bits, for [`joined_blocks`].
const SEARCHED_SPLIT_COST: f32 = 400.0;

/// A block's header, in bits: so much, and more for each symbol in its codes.
const HEADER_COST: f32 = 200.0;
const USED_SYM_COST: f32 = 3.5;

/// The symbols between two places where [`best_blocks`] may end a block, at least, if the
/// cheapest are asked for and if not; and the most such places where it is used without: in data
/// that compresses well, [`joined_blocks`] hardly ever sees enough difference between two chunks.
const EDGE_SYMS: usize = 256;
const QUICK_EDGE_SYMS: usize = 512;
const FEW_EDGES: usize = 12;

/// [`best_blocks`] looks no further for a block's end once it costs this many bits more than the
/// best so far.
const HOPELESS: f32 = 1000.0;

impl Fast {
    /// Where the blocks of the counted chunks end: that of the block from chunk `start` is at
    /// `start`. With `best`, the cheapest; without, only if the chunks have few symbols.
    #[inline(always)]
    pub(super) fn plan_blocks(&self, num_chunks: usize, best: bool) -> [usize; NUM_CHUNKS] {
        let mut ends = [0; NUM_CHUNKS];
        let chunks = &self.chunks[..num_chunks];
        // `compress_bound` allows one stored block's header for this many bytes.
        let len: usize = chunks.iter().map(|chunk| chunk.bytes).sum();
        let most = len.div_ceil(MIN_BLOCK_LENGTH);
        let counts = &self.counts[..num_chunks];
        let edge_syms = if best { EDGE_SYMS } else { QUICK_EDGE_SYMS };
        let mut edges = [false; NUM_CHUNKS];
        let (mut num_edges, mut syms) = (0, 0);
        for (edge, chunk) in edges.iter_mut().zip(chunks) {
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
        if num_edges > FEW_EDGES && !best || best_blocks(counts, &edges, &mut ends) > most {
            joined_blocks(counts, most, &mut ends);
        }
        ends
    }

    /// Writes the blocks. Before each, `prepare` may change the choices for its chunks, and its
    /// counts.
    #[inline(always)]
    pub(super) fn write_blocks(
        &mut self,
        ends: &[usize; NUM_CHUNKS],
        coder: &mut BlockCoder,
        data: &[u8],
        w: &mut BitWriter<'_>,
        prepare: impl Fn(&mut Self, &mut BlockCoder, Range<usize>, &mut Counts),
    ) {
        let num_chunks = data.len().div_ceil(CHUNK);
        let mut start = 0;
        while start < num_chunks {
            let next = ends[start];
            let is_last = next == num_chunks;
            let mut counts = self.counts[start];
            for more in &self.counts[start + 1..next] {
                add(&mut counts, more);
            }
            prepare(self, coder, start..next, &mut counts);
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
}

#[inline(always)]
pub(super) fn add(counts: &mut Counts, more: &Counts) {
    for (sum, &n) in counts.iter_mut().zip(more) {
        *sum += n;
    }
}

pub(super) fn set_freqs(coder: &mut BlockCoder, counts: &Counts) {
    let (litlen, offset) = counts.split_at(NUM_LITLEN_SYMS);
    coder.freqs.litlen.copy_from_slice(litlen);
    coder.freqs.offset.copy_from_slice(offset);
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
pub(super) fn entropy(counts: &[u32]) -> f32 {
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
    use super::*;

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
