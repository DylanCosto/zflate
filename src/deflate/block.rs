//! Ending a block: building its Huffman codes from the symbol frequencies, costing the three
//! block types exactly, and writing the cheapest.

use super::{
    bitstream::BitWriter,
    huffman::{codewords_from_lens, make_code},
    tables::{
        END_OF_BLOCK, FIRST_LEN_SYM, LENGTH_EXTRA_BITS, LENGTH_SLOT_BASE, LENGTH_TABLE_LEN,
        MAX_LITLEN_CODEWORD_LEN, MAX_MATCH_LEN, MAX_OFFSET_CODEWORD_LEN, MAX_PRE_CODEWORD_LEN,
        MIN_MATCH_LEN, NUM_LITERALS, NUM_LITLEN_SYMS, NUM_OFFSET_SLOTS, NUM_OFFSET_SYMS,
        NUM_PRECODE_SYMS, OFFSET_EXTRA_BITS, OFFSET_SLOT_BASE, OFFSET_SLOT_TABLE_LEN,
        PRECODE_EXTRA_BITS, PRECODE_LENS_PERMUTATION, length_slot, offset_slot, static_litlen_len,
    },
};
#[cfg(any(target_arch = "x86_64", feature = "fast-level1"))]
use super::{fast::Chunk, huffman::make_quick_code};

/// A run of literals and the match after it. The block's last sequence has no match
/// (length 0): it holds the literals after the last match.
#[derive(Clone, Copy, Debug, Default)]
pub(super) struct Sequence {
    pub(super) litrunlen: u32,
    /// The match's length, and its offset's slot above bit 9, so that the writer need not
    /// find the slot again; 8 bytes a sequence, as libdeflate's.
    length_and_slot: u16,
    offset: u16,
}

impl Sequence {
    pub(super) fn new(litrunlen: u32, length: u32, offset: u32, offset_slot: usize) -> Self {
        debug_assert!(length <= MAX_MATCH_LEN && offset <= 32768 && offset_slot < 32);
        Self {
            litrunlen,
            length_and_slot: (length | (offset_slot as u32) << 9) as u16,
            offset: offset as u16,
        }
    }

    /// The literals after a block's last match.
    pub(super) fn last(litrunlen: u32) -> Self {
        Self::new(litrunlen, 0, 0, 0)
    }

    fn length(self) -> u32 {
        u32::from(self.length_and_slot) & 0x1ff
    }

    fn offset_slot(self) -> usize {
        usize::from(self.length_and_slot >> 9)
    }
}

/// How often each symbol occurs in the block so far.
#[derive(Clone)]
pub(super) struct Freqs {
    pub(super) litlen: [u32; NUM_LITLEN_SYMS],
    pub(super) offset: [u32; NUM_OFFSET_SYMS],
}

impl Freqs {
    pub(super) fn reset(&mut self) {
        self.litlen.fill(0);
        self.offset.fill(0);
    }

    pub(super) fn literals(&self) -> &[u32; NUM_LITERALS] {
        self.litlen.first_chunk().expect("the literals come first")
    }

    #[inline(always)]
    pub(super) fn add_literal(&mut self, lit: u8) {
        self.litlen[usize::from(lit)] += 1;
    }

    #[inline(always)]
    pub(super) fn add_match(&mut self, length: u32, offset_slot: usize) {
        self.litlen[FIRST_LEN_SYM + length_slot(length)] += 1;
        self.offset[offset_slot & 31] += 1;
    }
}

/// A block's literal/length and offset codes.
#[derive(Clone)]
struct Codes {
    litlen_lens: [u8; NUM_LITLEN_SYMS],
    offset_lens: [u8; NUM_OFFSET_SYMS],
    litlen_codewords: [u32; NUM_LITLEN_SYMS],
    offset_codewords: [u32; NUM_OFFSET_SYMS],
}

impl Codes {
    const fn zeroed() -> Self {
        Self {
            litlen_lens: [0; NUM_LITLEN_SYMS],
            offset_lens: [0; NUM_OFFSET_SYMS],
            litlen_codewords: [0; NUM_LITLEN_SYMS],
            offset_codewords: [0; NUM_OFFSET_SYMS],
        }
    }

    /// RFC 1951's fixed codes.
    fn fixed() -> Self {
        let mut codes = Self::zeroed();
        for (sym, len) in codes.litlen_lens.iter_mut().enumerate() {
            *len = static_litlen_len(sym);
        }
        codes.offset_lens.fill(5);
        codewords_from_lens(&codes.litlen_lens, &mut codes.litlen_codewords);
        codewords_from_lens(&codes.offset_lens, &mut codes.offset_codewords);
        codes
    }
}

/// A dynamic block's code lengths, run-length coded with the precode.
struct Precode {
    freqs: [u32; NUM_PRECODE_SYMS],
    lens: [u8; NUM_PRECODE_SYMS],
    codewords: [u32; NUM_PRECODE_SYMS],
    /// Each a precode symbol, with its extra bits' value above bit 5.
    items: [u32; MAX_ITEMS],
    num_items: usize,
    num_litlen_syms: usize,
    num_offset_syms: usize,
    /// How many of the precode's lengths the header gives, in permuted order.
    num_explicit_lens: usize,
}

/// A position's choice on the near-optimal parser's path: a literal (`len` 1, the literal
/// above bit 9) or a match (`len`, the offset above bit 9), and the cost from there to the
/// block's end.
#[derive(Clone, Copy, Debug, Default)]
pub(super) struct OptimumNode {
    pub(super) cost_to_end: u32,
    pub(super) item: u32,
}

pub(super) const OPTIMUM_OFFSET_SHIFT: u32 = 9;
pub(super) const OPTIMUM_LEN_MASK: u32 = (1 << OPTIMUM_OFFSET_SHIFT) - 1;

/// What a block is made of: sequences of literals and matches, from the greedy and lazy
/// parsers, the near-optimal parser's path through the block's nodes, or the fast parser's
/// chunks.
pub(super) enum Body<'a> {
    Sequences(&'a [Sequence]),
    Optimum(&'a [OptimumNode]),
    #[cfg(any(target_arch = "x86_64", feature = "fast-level1"))]
    Chunks(&'a [Chunk]),
}

/// The state for ending blocks, kept between them and between calls.
pub(super) struct BlockCoder {
    pub(super) freqs: Freqs,
    codes: Codes,
    fixed: Codes,
    precode: Precode,
    /// The block's codewords as the writer wants them.
    write: WriteTables,
}

/// Each symbol's codeword with its length above bit 24 ([`packed`]): one load a symbol
/// for the writer, not two. A match length's entry has its extra bits after its codeword.
struct WriteTables {
    literal: [u32; NUM_LITERALS],
    length: [u32; LENGTH_TABLE_LEN],
    offset: [u32; OFFSET_SLOT_TABLE_LEN],
}

/// `bits` (at most 24 of them) and their count, in one word.
const fn packed(bits: u32, len: u32) -> u32 {
    bits | len << 24
}

/// The bits and their count from a [`packed`] entry.
#[inline(always)]
fn unpacked(entry: u32) -> (u32, u32) {
    (entry & 0xff_ffff, entry >> 24)
}

impl WriteTables {
    const fn zeroed() -> Self {
        Self {
            literal: [0; NUM_LITERALS],
            length: [0; LENGTH_TABLE_LEN],
            offset: [0; OFFSET_SLOT_TABLE_LEN],
        }
    }

    fn fill(&mut self, codes: &Codes) {
        let litlen = |sym: usize| {
            (
                codes.litlen_codewords[sym],
                u32::from(codes.litlen_lens[sym]),
            )
        };
        for (lit, entry) in self.literal.iter_mut().enumerate() {
            let (codeword, len) = litlen(lit);
            *entry = packed(codeword, len);
        }
        for len in MIN_MATCH_LEN..=MAX_MATCH_LEN {
            let slot = length_slot(len);
            let (codeword, codeword_len) = litlen(FIRST_LEN_SYM + slot);
            let extra = len - LENGTH_SLOT_BASE[slot];
            self.length[len as usize] = packed(
                codeword | extra << codeword_len,
                codeword_len + u32::from(LENGTH_EXTRA_BITS[slot]),
            );
        }
        for (slot, entry) in self.offset.iter_mut().enumerate().take(NUM_OFFSET_SYMS) {
            *entry = packed(
                codes.offset_codewords[slot],
                u32::from(codes.offset_lens[slot]),
            );
        }
    }
}

impl BlockCoder {
    pub(super) fn new() -> Self {
        Self {
            freqs: Freqs {
                litlen: [0; NUM_LITLEN_SYMS],
                offset: [0; NUM_OFFSET_SYMS],
            },
            codes: Codes::zeroed(),
            fixed: Codes::fixed(),
            precode: Precode {
                freqs: [0; NUM_PRECODE_SYMS],
                lens: [0; NUM_PRECODE_SYMS],
                codewords: [0; NUM_PRECODE_SYMS],
                items: [0; MAX_ITEMS],
                num_items: 0,
                num_litlen_syms: 0,
                num_offset_syms: 0,
                num_explicit_lens: 0,
            },
            write: WriteTables::zeroed(),
        }
    }

    /// Ends the block `data`, whose literals and matches `body` gives and whose symbols
    /// `self.freqs` counts: adds the end-of-block symbol, builds the codes, and writes the
    /// block as whichever type is smallest.
    pub(super) fn finish_block(
        &mut self,
        w: &mut BitWriter<'_>,
        data: &[u8],
        body: Body<'_>,
        is_final: bool,
    ) {
        self.freqs.litlen[END_OF_BLOCK] += 1;
        self.make_codes();
        self.flush_block(w, data, body, is_final);
    }

    /// As [`finish_block`](Self::finish_block), with codes that are built faster and are only
    /// nearly the best. Compiled for the caller's CPU features.
    #[cfg(any(target_arch = "x86_64", feature = "fast-level1"))]
    #[inline(always)]
    pub(super) fn finish_block_quick(
        &mut self,
        w: &mut BitWriter<'_>,
        data: &[u8],
        body: Body<'_>,
        is_final: bool,
    ) {
        self.freqs.litlen[END_OF_BLOCK] += 1;
        let codes = &mut self.codes;
        make_quick_code(
            MAX_LITLEN_CODEWORD_LEN,
            &self.freqs.litlen,
            &mut codes.litlen_lens,
            &mut codes.litlen_codewords,
        );
        make_quick_code(
            MAX_OFFSET_CODEWORD_LEN,
            &self.freqs.offset,
            &mut codes.offset_lens,
            &mut codes.offset_codewords,
        );
        self.build_precode(quick_precode);
        let costs = self.costs(data.len(), w.bitcount());
        self.write_block(w, data, body, is_final, costs);
    }

    /// Builds the block's codes from `self.freqs`, which counts the end-of-block symbol.
    pub(super) fn make_codes(&mut self) {
        let codes = &mut self.codes;
        make_code(
            MAX_LITLEN_CODEWORD_LEN,
            &self.freqs.litlen,
            &mut codes.litlen_lens,
            &mut codes.litlen_codewords,
        );
        make_code(
            MAX_OFFSET_CODEWORD_LEN,
            &self.freqs.offset,
            &mut codes.offset_lens,
            &mut codes.offset_codewords,
        );
    }

    /// Counts `block` as literals only, and builds codes for that.
    pub(super) fn choose_all_literals(&mut self, block: &[u8]) {
        self.freqs.reset();
        for &lit in block {
            self.freqs.add_literal(lit);
        }
        self.freqs.litlen[END_OF_BLOCK] += 1;
        self.make_codes();
    }

    /// The dynamic block's cost in bits with the codes built, but for BFINAL and BTYPE: what
    /// the near-optimal parser minimizes.
    pub(super) fn true_cost(&mut self) -> u32 {
        self.build_precode(make_code);
        self.costs(0, 0).0 - 3
    }

    /// The code lengths built, literal/length and offset.
    pub(super) fn lens(&self) -> (&[u8; NUM_LITLEN_SYMS], &[u8; NUM_OFFSET_SYMS]) {
        (&self.codes.litlen_lens, &self.codes.offset_lens)
    }

    /// The static codes' lengths.
    pub(super) fn fixed_lens(&self) -> (&[u8; NUM_LITLEN_SYMS], &[u8; NUM_OFFSET_SYMS]) {
        (&self.fixed.litlen_lens, &self.fixed.offset_lens)
    }

    /// Writes the block with the codes built, choosing its type by cost.
    pub(super) fn flush_block(
        &mut self,
        w: &mut BitWriter<'_>,
        data: &[u8],
        body: Body<'_>,
        is_final: bool,
    ) {
        self.build_precode(make_code);
        let costs = self.costs(data.len(), w.bitcount());
        self.write_block(w, data, body, is_final, costs);
    }

    /// Writes the block as the type with the lowest of [`costs`](Self::costs), once the codes
    /// and the precode are built.
    fn write_block(
        &mut self,
        w: &mut BitWriter<'_>,
        data: &[u8],
        body: Body<'_>,
        is_final: bool,
        (dynamic, fixed, stored): (u32, u32, u32),
    ) {
        debug_assert!(w.bitcount() <= 7 && !w.overflowed());
        let best = dynamic.min(fixed).min(stored);
        // Knowing the block's size, check once that it fits.
        if (w.bitcount() as usize + best as usize).div_ceil(8) > w.room() {
            w.set_overflow();
            return;
        }
        let start = w.bits_written();
        if best == stored {
            // DEFLATE's stored blocks hold at most 65,535 bytes.
            let mut pieces = data.chunks(usize::from(u16::MAX)).peekable();
            while let Some(piece) = pieces.next() {
                w.write_stored(is_final && pieces.peek().is_none(), piece);
            }
        } else {
            let use_fixed = best == fixed;
            if use_fixed {
                w.add(u32::from(is_final), 1);
                w.add(1, 2);
                w.flush();
            } else {
                self.write_dynamic_header(w, is_final);
            }
            let codes = if use_fixed { &self.fixed } else { &self.codes };
            let (end_of_block, end_of_block_len) = (
                codes.litlen_codewords[END_OF_BLOCK],
                u32::from(codes.litlen_lens[END_OF_BLOCK]),
            );
            // The body's loop works on a local writer, which the compiler keeps in
            // registers; through `w`, it would store the buffer back after every sequence.
            let mut local = std::mem::replace(w, BitWriter::new(&mut []));
            match body {
                Body::Sequences(seqs) => {
                    self.write.fill(codes);
                    write_sequences(&mut local, &self.write, data, seqs);
                }
                Body::Optimum(nodes) => {
                    self.write.fill(codes);
                    write_optimum(&mut local, &self.write, data.len(), nodes);
                }
                #[cfg(any(target_arch = "x86_64", feature = "fast-level1"))]
                Body::Chunks(chunks) => tokens::write(&mut local, codes, data, chunks),
            }
            *w = local;
            w.add(end_of_block, end_of_block_len);
            w.flush();
        }
        debug_assert!(
            w.overflowed() || w.bits_written() - start == best as usize,
            "the block took {} bits, not {best}",
            w.bits_written() - start
        );
    }

    /// The cost in bits of the block as dynamic, fixed (static) and stored blocks, from the
    /// bit position `bitcount` within a byte.
    #[inline(always)]
    fn costs(&self, block_len: usize, bitcount: u32) -> (u32, u32, u32) {
        let (freqs, codes, fixed, pre) = (&self.freqs, &self.codes, &self.fixed, &self.precode);
        // Every block starts with BFINAL and BTYPE.
        let mut dynamic = 3 + 5 + 5 + 4 + 3 * pre.num_explicit_lens as u32;
        let mut fixed_cost = 3;
        for ((&freq, &len), &extra) in pre.freqs.iter().zip(&pre.lens).zip(&PRECODE_EXTRA_BITS) {
            dynamic += freq * (u32::from(extra) + u32::from(len));
        }
        // Literals and the end-of-block symbol, which has no extra bits.
        let literals = freqs.litlen[..END_OF_BLOCK].iter();
        for (&freq, &len) in literals.clone().zip(&codes.litlen_lens) {
            dynamic += freq * u32::from(len);
        }
        for (&freq, &len) in literals.zip(&fixed.litlen_lens) {
            fixed_cost += freq * u32::from(len);
        }
        dynamic += u32::from(codes.litlen_lens[END_OF_BLOCK]);
        fixed_cost += u32::from(fixed.litlen_lens[END_OF_BLOCK]);
        for (slot, &extra) in LENGTH_EXTRA_BITS.iter().enumerate() {
            let sym = FIRST_LEN_SYM + slot;
            let extra = u32::from(extra);
            dynamic += freqs.litlen[sym] * (extra + u32::from(codes.litlen_lens[sym]));
            fixed_cost += freqs.litlen[sym] * (extra + u32::from(fixed.litlen_lens[sym]));
        }
        for (slot, &extra) in OFFSET_EXTRA_BITS[..NUM_OFFSET_SLOTS].iter().enumerate() {
            let extra = u32::from(extra);
            dynamic += freqs.offset[slot] * (extra + u32::from(codes.offset_lens[slot]));
            fixed_cost += freqs.offset[slot] * (extra + u32::from(fixed.offset_lens[slot]));
        }
        // A stored block pads to a byte after its header, then has LEN and NLEN; each
        // further 65,535 bytes take another 5-byte header.
        let pieces = block_len.div_ceil(usize::from(u16::MAX)).max(1) as u32;
        let stored =
            3 + ((bitcount + 3).wrapping_neg() & 7) + 32 + 40 * (pieces - 1) + 8 * block_len as u32;
        (dynamic, fixed_cost, stored)
    }

    /// Run-length codes the dynamic code's lengths and builds the precode for them, with
    /// [`make_code`] or as it does.
    #[inline(always)]
    fn build_precode(&mut self, make_code: impl Fn(u32, &[u32], &mut [u8], &mut [u32])) {
        let codes = &self.codes;
        let pre = &mut self.precode;
        // Trailing unused symbols need not be sent, down to 257 literal/length symbols and 1
        // offset symbol.
        pre.num_litlen_syms = 257
            + codes.litlen_lens[257..]
                .iter()
                .rposition(|&l| l != 0)
                .map_or(0, |i| i + 1);
        pre.num_offset_syms = 1 + codes.offset_lens[1..]
            .iter()
            .rposition(|&l| l != 0)
            .map_or(0, |i| i + 1);
        // The two codes' lengths are run-length coded as one sequence.
        let mut lens = [0u8; NUM_LITLEN_SYMS + NUM_OFFSET_SYMS];
        let num_lens = pre.num_litlen_syms + pre.num_offset_syms;
        lens[..pre.num_litlen_syms].copy_from_slice(&codes.litlen_lens[..pre.num_litlen_syms]);
        lens[pre.num_litlen_syms..num_lens]
            .copy_from_slice(&codes.offset_lens[..pre.num_offset_syms]);
        pre.num_items = precode_items(&lens[..num_lens], &mut pre.freqs, &mut pre.items);
        make_code(
            MAX_PRE_CODEWORD_LEN,
            &pre.freqs,
            &mut pre.lens,
            &mut pre.codewords,
        );
        // Trailing zero lengths, in the header's order, need not be sent either, down to 4.
        pre.num_explicit_lens = 4 + PRECODE_LENS_PERMUTATION[4..]
            .iter()
            .rposition(|&sym| pre.lens[usize::from(sym)] != 0)
            .map_or(0, |i| i + 1);
    }

    /// Writes a dynamic block's header: the code sizes, the precode's lengths, and the
    /// code lengths in the precode.
    fn write_dynamic_header(&self, w: &mut BitWriter<'_>, is_final: bool) {
        let pre = &self.precode;
        // A local writer stays in registers.
        let mut local = std::mem::replace(w, BitWriter::new(&mut []));
        local.add(u32::from(is_final), 1);
        local.add(2, 2);
        local.add(pre.num_litlen_syms as u32 - 257, 5);
        local.add(pre.num_offset_syms as u32 - 1, 5);
        local.add(pre.num_explicit_lens as u32 - 4, 4);
        // With the 7 bits that may be pending, 18 lengths more fit in the buffer: write the
        // first now, and the rest after a flush.
        let precode_len = |i: usize| u32::from(pre.lens[usize::from(PRECODE_LENS_PERMUTATION[i])]);
        local.add(precode_len(0), 3);
        local.flush();
        for i in 1..pre.num_explicit_lens {
            local.add(precode_len(i), 3);
        }
        local.flush();
        // Four items of at most 14 bits fit with the 7 pending bits.
        for items in pre.items[..pre.num_items].chunks(4) {
            for &item in items {
                let sym = (item & 0x1f) as usize;
                local.add(pre.codewords[sym], u32::from(pre.lens[sym]));
                local.add(item >> 5, u32::from(PRECODE_EXTRA_BITS[sym]));
            }
            local.flush();
        }
        *w = local;
    }
}

/// [`make_quick_code`] for the precode, whose symbols do not fill whole vectors.
#[cfg(any(target_arch = "x86_64", feature = "fast-level1"))]
#[inline(always)]
fn quick_precode(max_len: u32, freqs: &[u32], lens: &mut [u8], codewords: &mut [u32]) {
    let mut padded = ([0; 32], [0; 32], [0; 32]);
    padded.0[..freqs.len()].copy_from_slice(freqs);
    make_quick_code(max_len, &padded.0, &mut padded.1, &mut padded.2);
    lens.copy_from_slice(&padded.1[..lens.len()]);
    codewords.copy_from_slice(&padded.2[..codewords.len()]);
}

/// The most items [`precode_items`] makes, and room for it to write past them.
const MAX_ITEMS: usize = NUM_LITLEN_SYMS + NUM_OFFSET_SYMS + 2;

/// Run-length codes `lens` with the precode's symbols: 16 repeats the previous length 3 to
/// 6 times, 17 gives 3 to 10 zeros and 18 gives 11 to 138. Fills `freqs` and `items`, and
/// returns the number of items.
fn precode_items(
    lens: &[u8],
    freqs: &mut [u32; NUM_PRECODE_SYMS],
    items: &mut [u32; MAX_ITEMS],
) -> usize {
    /// What all but the longest runs become: up to three items, whichever the count, so that
    /// the runs' lengths, which hardly repeat, are not branched on.
    #[derive(Clone, Copy)]
    struct Run {
        /// The first two items; the first gets the run's length added.
        items: [u16; 2],
        /// Whether to add the length to the second too, as a mask. The third is the length.
        second: u16,
        count: u16,
    }
    /// The longest run of zeros, and of another length, in `RUNS`.
    const MAX_ZEROS: usize = 138;
    const MAX_OTHERS: usize = 7;
    /// By count, the runs of zeros, then those of another length.
    const RUNS: [Run; MAX_ZEROS + 1 + MAX_OTHERS + 1] = {
        let mut runs = [Run {
            items: [0, 0],
            second: u16::MAX,
            count: 0,
        }; MAX_ZEROS + 1 + MAX_OTHERS + 1];
        let mut n = 0;
        while n <= MAX_ZEROS {
            let (item, count) = match n {
                0..=2 => (0, n as u16),
                3..=10 => (17 | (n as u16 - 3) << 5, 1),
                _ => (18 | (n as u16 - 11) << 5, 1),
            };
            runs[n].items[0] = item;
            runs[n].count = count;
            n += 1;
        }
        let mut n = 0;
        while n <= MAX_OTHERS {
            let run = &mut runs[MAX_ZEROS + 1 + n];
            run.count = n as u16;
            if n >= 4 {
                run.items[1] = 16 | (n as u16 - 4) << 5;
                run.second = 0;
                run.count = 2;
            }
            n += 1;
        }
        runs
    };

    // A set bit for each position that differs from the one before it: the runs' starts and,
    // with a length that does not occur around them, the end.
    let mut padded = [u8::MAX; 1 + 6 * 64];
    padded[1..=lens.len()].copy_from_slice(lens);
    let mut starts = [0u8; 6 * 64];
    for ((start, a), b) in starts.iter_mut().zip(&padded).zip(&padded[1..]) {
        *start = u8::from(a != b);
    }
    let (mut n, mut start) = (0, 0);
    for (i, starts) in starts.as_chunks::<64>().0.iter().enumerate() {
        let mut bits = 0;
        for (i, eight) in starts.as_chunks::<8>().0.iter().enumerate() {
            // Moves each byte's bit to its place in the top byte.
            let eight = u64::from_le_bytes(*eight).wrapping_mul(0x0102_0408_1020_4080) >> 56;
            bits |= eight << (8 * i);
        }
        while bits != 0 {
            let end = 64 * i + bits.trailing_zeros() as usize;
            bits &= bits - 1;
            let len = u32::from(padded[1 + start]);
            let mut count = end - start;
            start = end;
            let is_other = usize::from(len != 0);
            let (runs, max) = (
                [0, MAX_ZEROS + 1][is_other],
                [MAX_ZEROS, MAX_OTHERS][is_other],
            );
            if count > max {
                crate::cold_path();
                if len == 0 {
                    while count > MAX_ZEROS {
                        items[n] = 18 | (138 - 11) << 5;
                        n += 1;
                        count -= 138;
                    }
                } else {
                    // The length, then repeats of it, but for the last few.
                    items[n] = len;
                    n += 1;
                    count -= 1;
                    while count >= 3 {
                        let repeats = count.min(6);
                        items[n] = 16 | (repeats as u32 - 3) << 5;
                        n += 1;
                        count -= repeats;
                    }
                }
            }
            let run = RUNS[runs + count];
            let to: &mut [u32; 3] = items[n..].first_chunk_mut().expect("room for three");
            to[0] = u32::from(run.items[0]) | len;
            to[1] = u32::from(run.items[1]) | len & u32::from(run.second);
            to[2] = len;
            n += usize::from(run.count);
        }
    }
    // Two tables, so that a repeated symbol does not wait for its own last count.
    let mut counts = [[0u32; 32]; 2];
    let (pairs, last) = items[..n].as_chunks::<2>();
    for &[a, b] in pairs {
        counts[0][(a & 0x1f) as usize] += 1;
        counts[1][(b & 0x1f) as usize] += 1;
    }
    if let [last] = last {
        counts[0][(last & 0x1f) as usize] += 1;
    }
    for (sym, freq) in freqs.iter_mut().enumerate() {
        *freq = counts[0][sym] + counts[1][sym];
    }
    n
}

/// Writes the block's literals and matches.
fn write_sequences(w: &mut BitWriter<'_>, tables: &WriteTables, data: &[u8], seqs: &[Sequence]) {
    let literal = |w: &mut BitWriter<'_>, lit: u8| {
        let (bits, len) = unpacked(tables.literal[usize::from(lit)]);
        w.add(bits, len);
    };
    let mut pos = 0;
    for seq in seqs {
        let run = &data[pos..pos + seq.litrunlen as usize];
        pos += run.len();
        // Four literals of at most 14 bits fit with the 7 pending bits.
        let (quads, rest) = run.as_chunks::<4>();
        for quad in quads {
            for &lit in quad {
                literal(w, lit);
            }
            w.flush();
        }
        // The last one to three, without a loop: runs are mostly short, and often empty,
        // between matches, which needs no flush.
        if let [a, ref more @ ..] = *rest {
            literal(w, a);
            if let [b, ref more @ ..] = *more {
                literal(w, b);
                if let [c, ..] = *more {
                    literal(w, c);
                }
            }
            w.flush();
        }
        let length = seq.length();
        if length == 0 {
            break;
        }
        write_match(w, tables, length, u32::from(seq.offset), seq.offset_slot());
        pos += length as usize;
    }
    debug_assert_eq!(pos, data.len());
}

/// Writes the near-optimal parser's path through the block's `len` bytes.
fn write_optimum(w: &mut BitWriter<'_>, tables: &WriteTables, len: usize, nodes: &[OptimumNode]) {
    let mut pos = 0;
    while pos < len {
        let item = nodes[pos].item;
        let (length, offset) = (item & OPTIMUM_LEN_MASK, item >> OPTIMUM_OFFSET_SHIFT);
        if length == 1 {
            let (bits, n) = unpacked(tables.literal[offset as usize & 0xff]);
            w.add(bits, n);
            w.flush();
        } else {
            write_match(w, tables, length, offset, offset_slot(offset));
        }
        pos += length as usize;
    }
    debug_assert_eq!(pos, len);
}

/// Writes a match: its length's codeword and extra bits (at most 19 bits), its offset's
/// codeword (15) and extra bits (13), 47 bits with the 7 that may be pending.
#[inline(always)]
fn write_match(w: &mut BitWriter<'_>, tables: &WriteTables, length: u32, offset: u32, slot: usize) {
    let (bits, len) = unpacked(tables.length[length as usize & (LENGTH_TABLE_LEN - 1)]);
    w.add(bits, len);
    let slot = slot & 31;
    let (bits, len) = unpacked(tables.offset[slot]);
    w.add(bits, len);
    w.add(
        offset - OFFSET_SLOT_BASE[slot],
        u32::from(OFFSET_EXTRA_BITS[slot]),
    );
    w.flush();
}

/// Writing the fast parser's tokens.
#[cfg(any(target_arch = "x86_64", feature = "fast-level1"))]
mod tokens {
    use super::{Codes, packed, unpacked};
    use crate::deflate::{
        bitstream::BitWriter,
        fast::{Chunk, NO_OFFSET, TOKEN_EXTRA_SHIFT, TOKEN_SLOT_SHIFT, TOKEN_SYMS, Token},
        tables::{
            FIRST_LEN_SYM, LENGTH_EXTRA_BITS, LENGTH_SLOT_BASE, MAX_LITLEN_CODEWORD_LEN,
            MIN_MATCH_LEN, NUM_LITERALS, OFFSET_EXTRA_BITS,
        },
    };

    /// What each part of a token becomes.
    struct Tables {
        /// A literal's codeword, or a length's and its extra bits, with their count above bit
        /// 24 ([`packed`]).
        syms: [u32; TOKEN_SYMS],
        /// An offset slot's codeword; its length above bit 16; that and its extra bits' count
        /// above bit 24. All 0 for a literal.
        slots: [u32; 32],
    }

    impl Tables {
        #[inline(always)]
        fn fill(&mut self, codes: &Codes) {
            let (literals, lengths) = self.syms.split_at_mut(NUM_LITERALS);
            let codewords = codes.litlen_codewords.iter().zip(&codes.litlen_lens);
            for (entry, (&codeword, &len)) in literals.iter_mut().zip(codewords) {
                *entry = packed(codeword, u32::from(len));
            }
            // A slot's lengths follow each other, and their extra bits count up from 0. The
            // longest match has a slot of its own, which overwrites the last of slot 27's.
            for (slot, (&base, &extra)) in
                LENGTH_SLOT_BASE.iter().zip(&LENGTH_EXTRA_BITS).enumerate()
            {
                let len = u32::from(codes.litlen_lens[FIRST_LEN_SYM + slot]);
                let codeword = codes.litlen_codewords[FIRST_LEN_SYM + slot];
                let entry = packed(codeword, len + u32::from(extra));
                let first = (base - MIN_MATCH_LEN) as usize;
                for (i, slot) in lengths[first..][..1 << extra].iter_mut().enumerate() {
                    *slot = entry | (i as u32) << len;
                }
            }
            for (slot, entry) in self.slots[..NO_OFFSET as usize].iter_mut().enumerate() {
                let len = u32::from(codes.offset_lens[slot]);
                let with_extra = len + u32::from(OFFSET_EXTRA_BITS[slot]);
                *entry = codes.offset_codewords[slot] | len << 16 | with_extra << 24;
            }
        }
    }

    /// Writes the chunks, whose bytes are `data`, but not the end of the block.
    pub(super) fn write(w: &mut BitWriter<'_>, codes: &Codes, data: &[u8], chunks: &[Chunk]) {
        #[cfg(target_arch = "x86_64")]
        if crate::deflate::fast::has_avx2() {
            // SAFETY: the CPU has the features.
            unsafe { write_avx2(w, codes, data, chunks) };
            return;
        }
        write_with::<false>(w, codes, data, chunks);
    }

    #[cfg(target_arch = "x86_64")]
    #[target_feature(enable = "avx2,bmi1,bmi2,lzcnt")]
    fn write_avx2(w: &mut BitWriter<'_>, codes: &Codes, data: &[u8], chunks: &[Chunk]) {
        write_with::<true>(w, codes, data, chunks);
    }

    /// With `AVX2`, called only where the CPU has the features of `write_avx2`.
    #[inline(always)]
    fn write_with<const AVX2: bool>(
        w: &mut BitWriter<'_>,
        codes: &Codes,
        data: &[u8],
        chunks: &[Chunk],
    ) {
        // Only what some chunk needs: blocks are often all literals or all tokens.
        let mut tables = Tables {
            syms: [0; TOKEN_SYMS],
            slots: [0; 32],
        };
        if chunks.iter().any(|chunk| chunk.tokens().is_some()) {
            tables.fill(codes);
        }
        // Codewords at the top of a word, and their lengths at its bottom.
        let mut at_top = [0; NUM_LITERALS];
        if chunks.iter().any(|chunk| chunk.tokens().is_none()) {
            let codewords = codes.litlen_codewords.iter().zip(&codes.litlen_lens);
            for (entry, (&codeword, &len)) in at_top.iter_mut().zip(codewords) {
                *entry = u64::from(codeword).rotate_right(u32::from(len)) | u64::from(len);
            }
        }
        let begin = chunks[0].begin;
        for chunk in chunks {
            match chunk.tokens() {
                None => write_literals(w, &at_top, &data[chunk.begin - begin..][..chunk.bytes]),
                Some(tokens) => {
                    #[cfg(target_arch = "x86_64")]
                    let tokens = if AVX2 {
                        // SAFETY: the caller's: the CPU has the features.
                        unsafe { x86::write(w, &tables, tokens) }
                    } else {
                        tokens
                    };
                    write_portable(w, &tables, tokens);
                }
            }
        }
    }

    /// Writes literals, four at a time. Each entry of `literals` has a codeword in its top bits
    /// and the codeword's length in its lowest.
    #[inline(always)]
    fn write_literals(w: &mut BitWriter<'_>, literals: &[u64; NUM_LITERALS], data: &[u8]) {
        // The codewords and the 7 bits that may be pending fit in the buffer.
        const _: () = assert!(4 * MAX_LITLEN_CODEWORD_LEN + 7 <= 63);
        // A local writer stays in registers.
        let mut local = std::mem::replace(w, BitWriter::new(&mut []));
        let (fours, rest) = data.as_chunks::<4>();
        for four in fours {
            // Each codeword pushes the earlier ones down from the top, and the lengths below
            // them out; a shift by an entry takes its low 6 bits, the length. The lengths add
            // up in the low bits of `len`.
            let (mut bits, mut len) = (0u64, 0u32);
            for &literal in four {
                let entry = literals[usize::from(literal)];
                bits = bits >> (entry & 63) | entry;
                len = len.wrapping_add(entry as u32);
            }
            let len = len & 63;
            local.add_long(bits >> (64 - len), len);
            local.flush();
        }
        for &literal in rest {
            let entry = literals[usize::from(literal)];
            let len = entry as u32 & 63;
            local.add_long((entry & !63).rotate_left(len), len);
            local.flush();
        }
        *w = local;
    }

    #[inline(always)]
    fn write_portable(w: &mut BitWriter<'_>, tables: &Tables, tokens: &[Token]) {
        for &token in tokens {
            // At most 47 bits with the 7 that may be pending.
            let (bits, len) = unpacked(tables.syms[token as usize & (TOKEN_SYMS - 1)]);
            w.add(bits, len);
            let slot = tables.slots[(token >> TOKEN_SLOT_SHIFT & 31) as usize];
            let codeword_len = slot >> 16 & 0xff;
            w.add(slot & 0xffff, codeword_len);
            w.add(token >> TOKEN_EXTRA_SHIFT, (slot >> 24) - codeword_len);
            w.flush();
        }
    }

    #[cfg(target_arch = "x86_64")]
    mod x86 {
        use std::arch::x86_64::*;

        use super::{BitWriter, TOKEN_EXTRA_SHIFT, TOKEN_SLOT_SHIFT, TOKEN_SYMS, Tables, Token};

        /// How many eights of tokens are looked up before they are written.
        const BATCH: usize = 16;
        /// Room for a batch's 64 pairs, at most 7 bytes each, and the last store's 8 bytes.
        const BATCH_ROOM: usize = 7 * 4 * BATCH + 8;

        /// Four numbers of 64 bits, aligned as vectors are.
        #[derive(Clone, Copy)]
        #[repr(C, align(32))]
        struct Four([u64; 4]);

        /// Writes the tokens eight at a time, and returns the rest: the last few, and any that
        /// come within [`BATCH_ROOM`] of the output's end.
        ///
        /// Where a store goes depends on the lengths looked up for all tokens before it, and a
        /// gather appears to wait until the addresses of all earlier stores are known. So the
        /// lookups go first, for a batch of tokens, and the bits are written after them;
        /// eight by eight, this took nearly twice as long.
        #[target_feature(enable = "avx2,bmi1,bmi2,lzcnt")]
        pub(super) fn write<'t>(
            w: &mut BitWriter<'_>,
            tables: &Tables,
            tokens: &'t [Token],
        ) -> &'t [Token] {
            // A local writer stays in registers.
            let mut local = std::mem::replace(w, BitWriter::new(&mut []));
            let mut pairs = [Four([0; 4]); BATCH];
            let mut lens = [Four([0; 4]); BATCH];
            let mut rest = tokens;
            while rest.len() >= 8 && local.room() >= BATCH_ROOM {
                let (batch, after) = rest.split_at((rest.len() / 8).min(BATCH) * 8);
                rest = after;
                let mut too_long = _mm256_setzero_si256();
                let eights = batch.as_chunks::<8>().0;
                for ((eight, pairs), lens) in eights.iter().zip(&mut pairs).zip(&mut lens) {
                    let (pair, len) = look_up(tables, eight);
                    too_long =
                        _mm256_or_si256(too_long, _mm256_cmpgt_epi64(len, _mm256_set1_epi64x(56)));
                    // SAFETY: each is 32 bytes, and aligned to them.
                    unsafe {
                        _mm256_store_si256(pairs.0.as_mut_ptr().cast(), pair);
                        _mm256_store_si256(lens.0.as_mut_ptr().cast(), len);
                    }
                }
                if _mm256_testz_si256(too_long, too_long) == 0 {
                    // Two long matches side by side.
                    crate::cold_path();
                    super::write_portable(&mut local, tables, batch);
                    continue;
                }
                for (pairs, lens) in pairs[..eights.len()].iter().zip(&lens) {
                    for (&pair, &len) in pairs.0.iter().zip(&lens.0) {
                        // SAFETY: the batch had `BATCH_ROOM` bytes: before this pair at most
                        // 63 others took 7 bytes each, and this one needs 8.
                        unsafe { local.add_and_flush_unchecked(pair, len as u32) };
                    }
                }
            }
            *w = local;
            rest
        }

        /// The bits of four pairs of tokens and their lengths. Where a length is over 56, the
        /// bits are wrong.
        #[target_feature(enable = "avx2,bmi1,bmi2,lzcnt")]
        #[inline]
        fn look_up(tables: &Tables, eight: &[Token; 8]) -> (__m256i, __m256i) {
            let low_half = _mm256_set1_epi64x(0xffff_ffff);
            // SAFETY: the array is 32 bytes.
            let token = unsafe { _mm256_loadu_si256(eight.as_ptr().cast()) };
            let sym = _mm256_and_si256(token, _mm256_set1_epi32(TOKEN_SYMS as i32 - 1));
            let slot = _mm256_and_si256(
                _mm256_srli_epi32::<{ TOKEN_SLOT_SHIFT as i32 }>(token),
                _mm256_set1_epi32(31),
            );
            // SAFETY: the indices are below 512 and 32, the tables' lengths.
            let (sym, slot) = unsafe {
                (
                    _mm256_i32gather_epi32::<4>(tables.syms.as_ptr().cast(), sym),
                    _mm256_i32gather_epi32::<4>(tables.slots.as_ptr().cast(), slot),
                )
            };
            // Each token's two halves: the symbol's bits, then the offset's codeword and extra
            // bits.
            let sym_len = _mm256_srli_epi32::<24>(sym);
            let sym = _mm256_and_si256(sym, _mm256_set1_epi32(0xff_ffff));
            let offset_len = _mm256_srli_epi32::<24>(slot);
            let codeword_len =
                _mm256_and_si256(_mm256_srli_epi32::<16>(slot), _mm256_set1_epi32(0xff));
            let extra = _mm256_srli_epi32::<{ TOKEN_EXTRA_SHIFT as i32 }>(token);
            let offset = _mm256_or_si256(
                _mm256_and_si256(slot, _mm256_set1_epi32(0xffff)),
                _mm256_sllv_epi32(extra, codeword_len),
            );
            let len = _mm256_add_epi32(sym_len, offset_len);
            // The even tokens and the odd ones, joined to 64 bits each.
            let even = _mm256_or_si256(
                _mm256_and_si256(sym, low_half),
                _mm256_sllv_epi64(
                    _mm256_and_si256(offset, low_half),
                    _mm256_and_si256(sym_len, low_half),
                ),
            );
            let odd = _mm256_or_si256(
                _mm256_srli_epi64::<32>(sym),
                _mm256_sllv_epi64(
                    _mm256_srli_epi64::<32>(offset),
                    _mm256_srli_epi64::<32>(sym_len),
                ),
            );
            let even_len = _mm256_and_si256(len, low_half);
            let odd_len = _mm256_srli_epi64::<32>(len);
            (
                _mm256_or_si256(even, _mm256_sllv_epi64(odd, even_len)),
                _mm256_add_epi64(even_len, odd_len),
            )
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn precode_runs() {
        let mut freqs = [0; NUM_PRECODE_SYMS];
        let mut items = [0; MAX_ITEMS];
        // 5 eights: one literal, then 16 repeating it 4 times.
        let n = precode_items(&[8; 5], &mut freqs, &mut items);
        assert_eq!(items[..n], [8, 16 | 1 << 5]);
        // 3 eights stay literal; 2 zeros stay literal; 140 zeros: 18 (138), then 2 literal.
        let mut lens = vec![8, 8, 8, 0, 0, 7];
        lens.extend([0; 140]);
        let n = precode_items(&lens, &mut freqs, &mut items);
        assert_eq!(items[..n], [8, 8, 8, 0, 0, 7, 18 | 127 << 5, 0, 0]);
        // 13 zeros: one 18.
        let n = precode_items(&[0; 13], &mut freqs, &mut items);
        assert_eq!(items[..n], [18 | 2 << 5]);
        // 10 zeros: 17 (10).
        let n = precode_items(&[0; 10], &mut freqs, &mut items);
        assert_eq!(items[..n], [17 | 7 << 5]);
        assert_eq!(freqs[17], 1);
    }

    /// The items of every run alone and between others say its length, as shortly as they can.
    #[test]
    fn precode_items_say_the_lengths() {
        let mut freqs = [0; NUM_PRECODE_SYMS];
        let mut items = [0; MAX_ITEMS];
        for (len, around) in [(0, 5), (7, 0), (7, 5)] {
            for count in 0..=318 {
                let mut lens = vec![around];
                lens.extend([len].repeat(count));
                lens.push(around);
                let n = precode_items(&lens, &mut freqs, &mut items);
                let mut said = Vec::new();
                let mut counts = [0; NUM_PRECODE_SYMS];
                for &item in &items[..n] {
                    let extra = (item >> 5) as usize;
                    counts[(item & 0x1f) as usize] += 1;
                    match item & 0x1f {
                        16 => said.extend([*said.last().expect("a length")].repeat(3 + extra)),
                        17 => said.extend([0].repeat(3 + extra)),
                        18 => said.extend([0].repeat(11 + extra)),
                        len => said.push(len as u8),
                    }
                }
                assert_eq!(said, lens);
                assert_eq!(freqs, counts);
                let shortest = match (len, count) {
                    (0, _) => count / 138 + [count % 138, 1][usize::from(count % 138 > 2)],
                    (_, 0) => 0,
                    _ => {
                        1 + (count - 1) / 6 + [(count - 1) % 6, 1][usize::from((count - 1) % 6 > 2)]
                    }
                };
                assert_eq!(n, 2 + shortest, "{count} of {len}");
            }
        }
    }
}
