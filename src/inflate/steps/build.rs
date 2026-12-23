//! Building the tables of the branch-free decoder.
//!
//! DEFLATE's codewords arrive with their first bit lowest, so in a table indexed by the next
//! bits of the input, the entries that start with one codeword are far apart. Were the index
//! read from its first bit down, they would be side by side: a codeword of `len` bits has the
//! `2^(bits - len)` entries from its value on, and what follows it in them is a whole table of
//! the codewords of up to `bits - len` bits, in order. So the table is filled in that order,
//! eight entries at a time, each the sum of what the codeword does and an entry of the smaller
//! table; then all of it is put in DEFLATE's order at once, by transposing squares of eight by
//! eight entries.

use std::arch::x86_64::*;

use super::super::table::{LITLEN_RESULTS, MAX_CODEWORD_LEN, NUM_LITLEN_SYMS, OFFSET_RESULTS};
use super::{
    BITS_SHIFT, COUNT_SHIFT, LAST_SHORT, MAX_BITS, MAX_ENTRIES, MAX_RUN, NO_OFFSET, RUN_SHIFT,
    SPLIT, SYM_SHIFT, Step, UNFUSED,
};

/// Entries in a vector.
const LANES: usize = 8;

/// The tables of up to `MAX_BITS - 1` index bits, one after another. Each has room for a whole
/// vector after its end.
const SMALLER_LEN: usize = smaller(MAX_BITS);

/// Where the table with `bits` index bits starts.
const fn smaller(bits: u32) -> usize {
    (1 << bits) + LANES * bits as usize
}

/// Room to build in, kept between blocks so that it need not be cleared.
#[derive(Debug)]
pub(super) struct Scratch {
    /// The table, in the order of the codewords' values.
    ordered: [u32; MAX_ENTRIES + LANES],
    /// What a second symbol adds to an entry, 0 where none fits: literals, and offsets or, in a
    /// block that is mostly literals, pairs of literals.
    seconds: [u32; SMALLER_LEN],
    others: [u32; SMALLER_LEN],
}

impl Scratch {
    pub(super) const fn new() -> Self {
        Self {
            ordered: [0; MAX_ENTRIES + LANES],
            seconds: [0; SMALLER_LEN],
            others: [0; SMALLER_LEN],
        }
    }
}

/// A literal/length code's symbols in codeword order.
pub(super) struct Sorted {
    /// `start[len]..start[len + 1]` are the places of the symbols of `len` bits, the unused
    /// ones first. The literals come first in each: up to `lit_end[len]`.
    pub(super) start: [usize; 17],
    pub(super) lit_end: [usize; 16],
    pub(super) syms: [u16; NUM_LITLEN_SYMS],
    pub(super) first_code: [u32; 16],
}

/// An offset code's symbols in codeword order, as far as steps use them.
pub(super) struct Offsets {
    /// For each length, the first codeword, and what each symbol adds to a step.
    first_code: [u32; 16],
    start: [u8; 17],
    adds: [u32; 32],
}

impl Offsets {
    /// Sorts the symbols of a code, or returns `None` for an incomplete one.
    #[inline(always)]
    pub(super) fn new(lens: &[u8]) -> Option<Self> {
        let mut counts = [0u8; 16];
        for &len in lens {
            counts[usize::from(len & 15)] += 1;
        }
        let mut r = Self {
            first_code: [0; 16],
            start: [0; 17],
            adds: [0; 32],
        };
        let mut code = 0;
        // The symbols of no bits are not in the code.
        counts[0] = 0;
        for (len, &count) in counts.iter().enumerate() {
            code <<= 1;
            r.first_code[len] = code;
            code += u32::from(count);
            r.start[len + 1] = r.start[len] + count;
        }
        if code != 1 << MAX_CODEWORD_LEN {
            return None;
        }
        let mut next = r.start;
        // The two symbols that the format doesn't have add nothing, as if they didn't fit.
        for (sym, &len) in lens.iter().enumerate() {
            if len != 0 {
                let place = &mut next[usize::from(len & 15)];
                if sym < 30 {
                    r.adds[usize::from(*place & 31)] =
                        (sym as u32) << SYM_SHIFT | u32::from(len) << BITS_SHIFT;
                }
                *place += 1;
            }
        }
        Some(r)
    }
}

/// The codewords, in order, and the entries each has: writes them from the first on. All
/// writes are of whole vectors, so they reach past the entries meant; those are written later.
struct Filler<'a> {
    table: &'a mut [u32],
    /// The entries written, or meant to be.
    len: usize,
}

impl Filler<'_> {
    /// Appends `n` entries, a power of two: `base` plus the first `n` of `adds`.
    #[target_feature(enable = "avx2")]
    #[inline]
    fn sums(&mut self, n: usize, base: u32, adds: &[u32]) {
        let to = &mut self.table[self.len..][..n.next_multiple_of(LANES)];
        let adds = &adds[..n.next_multiple_of(LANES)];
        let base = _mm256_set1_epi32(base as i32);
        for (to, adds) in to
            .as_chunks_mut::<LANES>()
            .0
            .iter_mut()
            .zip(adds.as_chunks::<LANES>().0)
        {
            store(to, _mm256_add_epi32(base, load(adds)));
        }
        self.len += n;
    }

    /// Appends `n` entries of `value`, `n` a power of two or, for the last entries, any number.
    #[target_feature(enable = "avx2")]
    #[inline]
    fn fill(&mut self, n: usize, value: u32) {
        let to = &mut self.table[self.len..][..n.next_multiple_of(LANES)];
        for to in to.as_chunks_mut::<LANES>().0 {
            store(to, _mm256_set1_epi32(value as i32));
        }
        self.len += n;
    }

    /// Appends `n` entries, a power of two: the match `run` with each of `offsets` whose symbol
    /// is at least `nearest`, and `split` where it is not, or there is none.
    #[target_feature(enable = "avx2")]
    #[inline]
    fn matches(&mut self, n: usize, run: u32, offsets: &[u32], nearest: u32, split: u32) {
        let to = &mut self.table[self.len..][..n.next_multiple_of(LANES)];
        let offsets = &offsets[..n.next_multiple_of(LANES)];
        let (run, split) = (
            _mm256_set1_epi32(run as i32),
            _mm256_set1_epi32(split as i32),
        );
        let sym = _mm256_set1_epi32(31 << SYM_SHIFT);
        let below = _mm256_set1_epi32((nearest << SYM_SHIFT) as i32 - 1);
        for (to, offsets) in to
            .as_chunks_mut::<LANES>()
            .0
            .iter_mut()
            .zip(offsets.as_chunks::<LANES>().0)
        {
            let offsets = load(offsets);
            let far = _mm256_cmpgt_epi32(_mm256_and_si256(offsets, sym), below);
            store(
                to,
                _mm256_blendv_epi8(split, _mm256_add_epi32(run, offsets), far),
            );
        }
        self.len += n;
    }
}

#[target_feature(enable = "avx2")]
#[inline]
fn load(from: &[u32; LANES]) -> __m256i {
    // SAFETY: the array is 32 bytes.
    unsafe { _mm256_loadu_si256(from.as_ptr().cast()) }
}

#[target_feature(enable = "avx2")]
#[inline]
fn store(to: &mut [u32; LANES], v: __m256i) {
    // SAFETY: the array is 32 bytes.
    unsafe { _mm256_storeu_si256(to.as_mut_ptr().cast(), v) }
}

/// Makes the tables of 0 to `most` index bits with what single symbols add: for each `len`,
/// the codewords from `first(len)`'s first on add its second's elements, in turn.
#[target_feature(enable = "avx2")]
#[inline]
fn single<I: Iterator<Item = u32>>(
    tables: &mut [u32; SMALLER_LEN],
    most: u32,
    first: impl Fn(usize) -> (u32, I),
) {
    tables[smaller(0)] = 0;
    for bits in 1..=most.min(MAX_BITS - 1) {
        // Each entry twice, and then the codewords of this length.
        let (from, to) = tables.split_at_mut(smaller(bits));
        let from = &from[smaller(bits - 1)..];
        for (to, from) in to[..(1usize << bits).next_multiple_of(LANES)]
            .as_chunks_mut::<LANES>()
            .0
            .iter_mut()
            .zip(from.as_chunks::<{ LANES / 2 }>().0)
        {
            // SAFETY: the array is 16 bytes.
            let four = unsafe { _mm_loadu_si128(from.as_ptr().cast()) };
            let four = _mm256_cvtepu32_epi64(four);
            store(to, _mm256_or_si256(four, _mm256_slli_epi64::<32>(four)));
        }
        let (code, adds) = first(bits as usize);
        for (to, add) in to[code as usize..].iter_mut().zip(adds) {
            *to = add;
        }
    }
}

/// Builds the table of steps, with `bits` index bits, and what each takes.
#[target_feature(enable = "avx2")]
#[inline]
pub(super) fn steps(
    scratch: &mut Scratch,
    steps: &mut [Step; MAX_ENTRIES],
    totals: &mut [u8; MAX_ENTRIES],
    lits: &Sorted,
    offsets: Option<&Offsets>,
    bits: u32,
) {
    let Scratch {
        ordered,
        seconds,
        others,
    } = scratch;
    // The shortest literal, and the shortest length with its extra bits, that a step can have
    // something after.
    let lens = 1..=bits as usize;
    let shortest_literal = lens
        .clone()
        .find(|&len| lits.start[len] != lits.lit_end[len]);
    if let Some(shortest) = shortest_literal {
        single(seconds, bits - shortest as u32, |len| {
            let syms = &lits.syms[lits.start[len]..lits.lit_end[len]];
            let adds = 1 << COUNT_SHIFT | (len as u32) << BITS_SHIFT;
            (
                lits.first_code[len],
                syms.iter().map(move |&sym| u32::from(sym) << 8 | adds),
            )
        });
    }
    let shortest_length = lens
        .clone()
        .find(|&len| lits.lit_end[len] != lits.start[len + 1]);
    if let (Some(offsets), Some(shortest)) = (offsets, shortest_length) {
        single(others, bits - shortest as u32, |len| {
            let places = usize::from(offsets.start[len])..usize::from(offsets.start[len + 1]);
            (
                offsets.first_code[len],
                offsets.adds[places].iter().copied(),
            )
        });
    }

    let mut to = Filler {
        table: ordered,
        len: 0,
    };
    for len in lens {
        // The index bits left after a codeword of this length.
        let rest = bits - len as u32;
        let after = &seconds[smaller(rest)..];
        let base = NO_OFFSET << SYM_SHIFT | 1 << COUNT_SHIFT | (len as u32) << BITS_SHIFT;
        for &sym in &lits.syms[lits.start[len]..lits.lit_end[len]] {
            to.sums(1 << rest, base | u32::from(sym), after);
        }
        for &sym in &lits.syms[lits.lit_end[len]..lits.start[len + 1]] {
            let sym = usize::from(sym);
            if sym == 256 {
                to.fill(1 << rest, UNFUSED);
                continue;
            }
            let (base, extra) = (LITLEN_RESULTS[sym] >> 16, LITLEN_RESULTS[sym] & 0xff);
            let split = UNFUSED | base | (len as u32) << BITS_SHIFT | extra << RUN_SHIFT;
            if sym > LAST_SHORT || extra > rest || offsets.is_none() {
                to.fill(1 << rest, split);
                continue;
            }
            // The extra bits are a number, whose lowest bit comes first.
            let rest = rest - extra;
            let after = &others[smaller(rest)..];
            for i in 0..1u32 << extra {
                let run = base + (i.reverse_bits() >> 1 >> (31 - extra));
                if run as usize > MAX_RUN {
                    to.fill(1 << rest, split);
                    continue;
                }
                let own = run << RUN_SHIFT | (len as u32 + extra) << BITS_SHIFT;
                to.matches(1 << rest, own, after, NEAREST[run as usize], split);
            }
        }
    }
    // Longer codewords.
    let written = to.len;
    to.fill((1 << bits) - written, UNFUSED);

    in_input_order(ordered, steps, bits);
    totals_of(steps, totals, bits);
}

/// The first offset symbol with no offset below each length: such a match does not overlap
/// itself.
const NEAREST: [u32; MAX_RUN + 1] = {
    let mut nearest = [0; MAX_RUN + 1];
    let mut run = 0;
    while run <= MAX_RUN {
        while OFFSET_RESULTS[nearest[run] as usize] >> 16 < run as u32 {
            nearest[run] += 1;
        }
        run += 1;
    }
    nearest
};

/// Builds the table of a block that is mostly literals: see [`ENTRY_LITERALS`](super::ENTRY_LITERALS).
#[target_feature(enable = "avx2")]
#[inline]
pub(super) fn literals(
    scratch: &mut Scratch,
    steps: &mut [Step; MAX_ENTRIES],
    lits: &Sorted,
    bits: u32,
) {
    let Scratch {
        ordered,
        seconds: thirds,
        others: pairs,
    } = scratch;
    let literals = |len: usize| &lits.syms[lits.start[len]..lits.lit_end[len]];
    let lens = 1..=bits as usize;
    if let Some(shortest) = lens.clone().find(|&len| !literals(len).is_empty()) {
        let shortest = shortest as u32;
        single(thirds, bits.saturating_sub(2 * shortest), |len| {
            let adds = 1 << 6 | len as u32;
            (
                lits.first_code[len],
                literals(len)
                    .iter()
                    .map(move |&sym| u32::from(sym) << 24 | adds),
            )
        });
    }
    // What a second literal and the one after it add, for each number of bits left after a
    // first one.
    for first in lens.clone().filter(|&len| !literals(len).is_empty()) {
        let bits = bits - first as u32;
        let mut to = Filler {
            table: &mut pairs[smaller(bits)..],
            len: 0,
        };
        for len in 1..=bits as usize {
            let rest = bits - len as u32;
            let after = &thirds[smaller(rest)..];
            for &sym in literals(len) {
                to.sums(1 << rest, u32::from(sym) << 16 | 1 << 6 | len as u32, after);
            }
            let others = lits.start[len + 1] - lits.lit_end[len];
            to.fill(others << rest, 0);
        }
        let written = to.len;
        to.fill((1 << bits) - written, 0);
    }

    let mut to = Filler {
        table: ordered,
        len: 0,
    };
    for len in lens {
        let rest = bits - len as u32;
        let after = &pairs[smaller(rest)..];
        for &sym in literals(len) {
            to.sums(1 << rest, u32::from(sym) << 8 | 1 << 6 | len as u32, after);
        }
        for &sym in &lits.syms[lits.lit_end[len]..lits.start[len + 1]] {
            let result = LITLEN_RESULTS[usize::from(sym)];
            let entry = if sym == 256 {
                0
            } else {
                result >> 16 << 16 | (len as u32) << 8 | (len as u32 + (result & 0xff))
            };
            to.fill(1 << rest, entry);
        }
    }
    let written = to.len;
    to.fill((1 << bits) - written, 0);
    in_input_order(ordered, steps, bits);
}

/// Copies the `2^bits` entries of `from`, each to the place whose number has the
/// same bits in reverse.
///
/// Of the index's bits, the highest three pick one of eight vectors, the lowest three an entry in
/// it. Transposing the eight swaps these, for each value of the bits between; the order of the
/// vectors, before and after, reverses each three.
#[target_feature(enable = "avx2")]
#[inline]
fn in_input_order(from: &[u32; MAX_ENTRIES + LANES], to: &mut [Step; MAX_ENTRIES], bits: u32) {
    const REVERSED: [usize; LANES] = [0, 4, 2, 6, 1, 5, 3, 7];
    assert!((6..=MAX_BITS).contains(&bits));
    let row = 1usize << (bits - 3);
    let middle = bits - 6;
    let (from, to) = (from.as_ptr(), to.as_mut_ptr().cast::<u32>());
    for i in 0..1usize << middle {
        // SAFETY: `row * 8` is `2^bits`, at most the entries of both, and `8 * i + 8` at most
        // `row`. A `Step` is a `u32`.
        let r: [__m256i; LANES] = std::array::from_fn(|k| unsafe {
            _mm256_loadu_si256(from.add(REVERSED[k] * row + LANES * i).cast())
        });
        let pair = |a: usize, b: usize| {
            (
                _mm256_unpacklo_epi32(r[a], r[b]),
                _mm256_unpackhi_epi32(r[a], r[b]),
            )
        };
        let ((a, b), (c, d), (e, f), (g, h)) = (pair(0, 1), pair(2, 3), pair(4, 5), pair(6, 7));
        let halves = [
            (_mm256_unpacklo_epi64(a, c), _mm256_unpacklo_epi64(e, g)),
            (_mm256_unpackhi_epi64(a, c), _mm256_unpackhi_epi64(e, g)),
            (_mm256_unpacklo_epi64(b, d), _mm256_unpacklo_epi64(f, h)),
            (_mm256_unpackhi_epi64(b, d), _mm256_unpackhi_epi64(f, h)),
        ];
        let i = i.reverse_bits() >> 1 >> (usize::BITS - 1 - middle);
        for (k, (low, high)) in halves.into_iter().enumerate() {
            // SAFETY: as for the loads.
            unsafe {
                _mm256_storeu_si256(
                    to.add(REVERSED[k] * row + LANES * i).cast(),
                    _mm256_permute2x128_si256::<0x20>(low, high),
                );
                _mm256_storeu_si256(
                    to.add(REVERSED[k + 4] * row + LANES * i).cast(),
                    _mm256_permute2x128_si256::<0x31>(low, high),
                );
            }
        }
    }
}

/// Works out what each step takes from the rest of it: the codewords' bits and an offset's
/// extra bits. Where the symbol is [`UNFUSED`]'s, the run is a length's extra bits, and
/// [`SPLIT`] is added.
#[target_feature(enable = "avx2")]
#[inline]
fn totals_of(steps: &[Step; MAX_ENTRIES], totals: &mut [u8; MAX_ENTRIES], bits: u32) {
    // The fields in the upper half of a step.
    const COUNT: i32 = COUNT_SHIFT as i32 - 16;
    const BITS: i32 = BITS_SHIFT as i32 - 16;
    const RUN: i32 = RUN_SHIFT as i32 - 16;
    const _: () = assert!(SYM_SHIFT == 16 && COUNT == 5);
    let len = 1usize << bits;
    let steps = steps[..len].as_chunks::<32>().0;
    for (totals, steps) in totals[..len].as_chunks_mut::<32>().0.iter_mut().zip(steps) {
        let upper = |i: usize| {
            // SAFETY: 8 of the 32 steps from `8 * i` on, for `i` up to 3.
            let steps = unsafe { _mm256_loadu_si256(steps.as_ptr().add(8 * i).cast()) };
            _mm256_srli_epi32::<16>(steps)
        };
        let (a, b) = (
            _mm256_packus_epi32(upper(0), upper(1)),
            _mm256_packus_epi32(upper(2), upper(3)),
        );
        let low = _mm256_set1_epi16(31);
        let sym = _mm256_packus_epi16(_mm256_and_si256(a, low), _mm256_and_si256(b, low));
        let low = _mm256_set1_epi16(15);
        let bits = _mm256_packus_epi16(
            _mm256_and_si256(_mm256_srli_epi16::<BITS>(a), low),
            _mm256_and_si256(_mm256_srli_epi16::<BITS>(b), low),
        );
        let run = _mm256_packus_epi16(_mm256_srli_epi16::<RUN>(a), _mm256_srli_epi16::<RUN>(b));
        // Offset symbols from 4 on have one less than half their number of extra bits.
        let half = _mm256_and_si256(_mm256_srli_epi16::<1>(sym), _mm256_set1_epi8(15));
        let extra = _mm256_subs_epu8(half, _mm256_set1_epi8(1));
        let is_offset = _mm256_cmpgt_epi8(_mm256_set1_epi8(NO_OFFSET as i8), sym);
        let is_split = _mm256_cmpeq_epi8(sym, _mm256_set1_epi8((UNFUSED >> SYM_SHIFT) as i8));
        let split = _mm256_or_si256(run, _mm256_set1_epi8(SPLIT as i8));
        let total = _mm256_add_epi8(
            bits,
            _mm256_or_si256(
                _mm256_and_si256(is_offset, extra),
                _mm256_and_si256(is_split, split),
            ),
        );
        // The packs took four entries from each vector's lower half, and then its upper one.
        let total = _mm256_permutevar8x32_epi32(total, _mm256_setr_epi32(0, 4, 1, 5, 2, 6, 3, 7));
        // SAFETY: the array is 32 bytes.
        unsafe { _mm256_storeu_si256(totals.as_mut_ptr().cast(), total) };
    }
}
