//! An experimental x86-64 decoder whose common table entries are all applied by the same
//! instructions: store two bytes, then copy 32. A literal entry copies nothing it keeps, and
//! a short match stores nothing it keeps, so no branch tells the two apart.
//!
//! The idea is that of the decoder in Rattle's zlib example
//! (<https://github.com/anthropics/rattle>); this is an independent implementation on
//! zflate's own bit reader, header parser and offset table.
//!
//! It only ever answers `Some` for a stream it decoded in full. For anything else (an invalid
//! stream, no room, an incomplete literal/length code) it answers `None`, and the caller
//! decodes the stream again with the ordinary decoder, which then decides the result.

use super::bits::{Bits, CONSUMABLE, mask};
use super::table::{
    self, EXCEPTIONAL, LITLEN_RESULTS, MAX_CODEWORD_LEN, NUM_LITLEN_SYMS, NUM_OFFSET_SYMS,
    OFFSET_ENOUGH, OFFSET_RESULTS, OFFSET_TABLEBITS, Pairs, TableBits,
};
use super::x86::copy_vectors;
use super::{
    FastBits, Inflated, Tables, copy_match, extra_bits, read_code_lengths, subtable_index,
};
use crate::alloc::try_box;

/// The most bits that index the main table.
const MAX_BITS: u32 = 12;
const MAX_ENTRIES: usize = 1 << MAX_BITS;

/// In [`Steps::totals`]: with a length's total bits added, a length whose offset is looked
/// up separately. Alone, an entry that says nothing: the end of the block, or a codeword
/// longer than the table's index.
const SPLIT: u8 = 128;

/// The longest match that is one step.
const MAX_RUN: usize = 31;

/// The bytes a step copies.
const COPY: usize = 32;

/// How far back a literal step copies from, to no effect: clear of the last few stores, which
/// the load would otherwise have to wait for.
const AWAY: usize = 128;

/// The most output one whole step writes past where it starts.
const STEP_SLACK: usize = 2 + COPY;

/// The most output one iteration of the fast loop writes past where it starts: two whole
/// steps. A match looked up in two parts checks its own room.
const FAST_WRITTEN: usize = 2 * STEP_SLACK;

/// The most input one iteration reads past where it starts: one refill.
const FAST_READ: usize = 8;

/// The most bits a whole step takes: the index, and the offset's extra bits after it.
const STEP_BITS: u32 = MAX_BITS + 13;

// A refill counts at least `CONSUMABLE` bits but fills all 64. Two whole steps, or a length
// and an offset, leave enough of them for the next lookup.
const _: () = assert!(2 * STEP_BITS <= CONSUMABLE && 64 - 2 * STEP_BITS >= MAX_BITS);
const SPLIT_BITS: u32 = MAX_BITS + 5 + 15 + 13;
const _: () = assert!(SPLIT_BITS <= CONSUMABLE && 64 - SPLIT_BITS >= MAX_BITS);

/// What a table entry does: writes some literals, then copies some bytes from further back.
///
/// - bits 0-15: two literals, of which it writes the first [`count`](Self::count). In a
///   [`SPLIT`] entry, the length's base.
/// - bits 16-20: the offset's symbol, or [`NO_OFFSET`].
/// - bits 21-25: the bytes to copy.
/// - bits 26-27: how many literals.
/// - bits 28-31: the bits of the codewords, which the extra bits follow.
///
/// Half the size of a layout with the offset's base and mask in it, which is worth more than
/// the lookup of the base: the table is copied over as it is built, and shares the L1 cache
/// with the output.
#[derive(Clone, Copy, Debug, Eq, PartialEq)]
struct Step(u32);

/// An offset "symbol" whose base is [`AWAY`].
const NO_OFFSET: u32 = 30;

/// The offsets' bases by symbol. The last can't come up: [`build`] fuses neither 30 nor 31.
static OFFSET_BASES: [u16; 32] = {
    let mut bases = [AWAY as u16; 32];
    let mut sym = 0;
    while sym < 30 {
        bases[sym] = (OFFSET_RESULTS[sym] >> 16) as u16;
        sym += 1;
    }
    bases
};

impl Step {
    #[inline(always)]
    fn literals(low: u16, count: u32, bits: u32) -> Self {
        Self(u32::from(low) | NO_OFFSET << 16 | count << 26 | bits << 28)
    }

    #[inline(always)]
    fn count(self) -> usize {
        (self.0 >> 26 & 3) as usize
    }

    #[inline(always)]
    fn run(self) -> usize {
        (self.0 >> 21 & 31) as usize
    }

    /// The value of the extra bits, of the `total` bits at the start of `buf`.
    #[inline(always)]
    fn extra(self, buf: u64, total: u8) -> usize {
        ((buf & mask(u32::from(total & 63))) >> (self.0 >> 28)) as usize
    }

    #[inline(always)]
    fn distance(self, buf: u64, total: u8) -> usize {
        usize::from(OFFSET_BASES[(self.0 >> 16 & 31) as usize]) + self.extra(buf, total)
    }

    /// The length that a [`SPLIT`] entry stands for.
    #[inline(always)]
    fn length(self, buf: u64, total: u8) -> usize {
        usize::from(self.0 as u16) + self.extra(buf, total)
    }
}

/// The tables of a block's codes.
#[derive(Debug)]
pub(crate) struct Steps {
    steps: [Step; MAX_ENTRIES],
    /// The bits each entry takes, apart from the rest of it because the next lookup waits
    /// for them.
    totals: [u8; MAX_ENTRIES],
    offset: [u32; OFFSET_ENOUGH],
    /// The literal/length symbols in codeword order, and for each length the first codeword
    /// and its place there: for codewords longer than the table's index.
    sorted: [u16; NUM_LITLEN_SYMS],
    first_code: [u32; 16],
    first_place: [u32; 17],
    bits: u32,
    /// The tables are those of the static codes, with this many index bits.
    static_bits: u32,
}

impl Steps {
    pub(crate) fn try_new() -> Option<Box<Self>> {
        try_box(Self {
            steps: [Step::literals(0, 0, 0); MAX_ENTRIES],
            totals: [0; MAX_ENTRIES],
            offset: [0; OFFSET_ENOUGH],
            sorted: [0; NUM_LITLEN_SYMS],
            first_code: [0; 16],
            first_place: [0; 17],
            bits: 0,
            static_bits: 0,
        })
    }
}

/// Whether the CPU has what [`inflate`] needs.
pub(crate) fn available() -> bool {
    !cfg!(feature = "force-portable")
        && is_x86_feature_detected!("bmi2")
        && is_x86_feature_detected!("avx2")
}

/// Whether this decoder is the faster one for a stream of `compressed` bytes that inflates to
/// about `inflated`. Its tables cost more to build than plain ones, so as with literal pairs,
/// they need data that compresses little, which has many symbols to each table.
pub(crate) fn pays(compressed: usize, inflated: usize) -> bool {
    cfg!(feature = "branchless-always") || super::pairs_pay(compressed, inflated)
}

/// Inflates the stream at the start of `data`, or gives up on it.
///
/// # Safety
///
/// [`available`] must hold.
#[target_feature(enable = "bmi2,avx2")]
pub(crate) fn inflate(
    t: &mut Tables,
    s: &mut Steps,
    data: &[u8],
    out: &mut [u8],
) -> Option<Inflated> {
    let most = index_bits(data.len());
    let mut bits = Bits::new(data);
    let mut pos = 0;
    loop {
        bits.refill().ok()?;
        let header = bits.buf();
        match (header >> 1) & 3 {
            0 => {
                bits.consume(3);
                let rest = bits.align_to_byte().ok()?;
                let &[a, b, c, d, ref body @ ..] = rest else {
                    return None;
                };
                let len = u16::from_le_bytes([a, b]);
                if len != !u16::from_le_bytes([c, d]) {
                    return None;
                }
                let len = usize::from(len);
                out.get_mut(pos..pos + len)?
                    .copy_from_slice(body.get(..len)?);
                bits.skip(4 + len);
                pos += len;
            }
            1 => {
                bits.consume(3);
                if s.static_bits != most {
                    let mut lens = [8; NUM_LITLEN_SYMS];
                    lens[144..256].fill(9);
                    lens[256..280].fill(7);
                    build(s, &lens, &[5; NUM_OFFSET_SYMS], most)?;
                    s.static_bits = most;
                }
                block(s, &mut bits, out, &mut pos)?;
            }
            2 => {
                let (num_litlen, num_offset) = read_code_lengths(t, &mut bits).ok()?;
                let (litlen, rest) = t.lens.split_at(num_litlen);
                s.static_bits = 0;
                build(s, litlen, &rest[..num_offset], most)?;
                block(s, &mut bits, out, &mut pos)?;
            }
            _ => return None,
        }
        if header & 1 != 0 {
            break;
        }
    }
    Some(Inflated {
        consumed: bits.consumed().ok()?,
        written: pos,
    })
}

/// The index bits that a stream of `compressed` bytes repays.
fn index_bits(compressed: usize) -> u32 {
    match compressed {
        0..500 => 9,
        500..1500 => 10,
        1500..6000 => 11,
        _ => MAX_BITS,
    }
}

/// Decodes the rest of a Huffman block.
#[inline(always)]
fn block(s: &Steps, bits: &mut Bits<'_>, out: &mut [u8], pos: &mut usize) -> Option<()> {
    loop {
        let (data, in_pos, _, _) = bits.fast_state();
        if data.len() - in_pos > FAST_READ
            && *pos > AWAY + 1
            && *pos < out.len().saturating_sub(FAST_WRITTEN)
        {
            // SAFETY: `inflate` requires the features, and the room was just checked.
            unsafe { fast(s, bits, out, pos)? };
        }
        if careful(s, bits, out, pos)? {
            return Some(());
        }
    }
}

/// Decodes one entry of any kind, with every bound checked. Returns whether it was the end of
/// the block.
#[inline(never)]
fn careful(s: &Steps, bits: &mut Bits<'_>, out: &mut [u8], pos: &mut usize) -> Option<bool> {
    bits.refill().ok()?;
    let buf = bits.buf();
    let at = (buf & mask(s.bits)) as usize;
    let (step, total) = (s.steps[at], s.totals[at]);
    if total < SPLIT {
        let (count, run) = (step.count(), step.run());
        out.get_mut(*pos..*pos + count)?
            .copy_from_slice(&step.0.to_le_bytes()[..count]);
        *pos += count;
        if run > 0 {
            copy_checked(out, pos, step.distance(buf, total), run)?;
        }
        bits.consume(u32::from(total));
        return Some(false);
    }
    let length = if total == SPLIT {
        let (sym, len) = long_codeword(s, buf)?;
        bits.consume(len);
        match sym {
            0..256 => {
                *out.get_mut(*pos)? = sym as u8;
                *pos += 1;
                return Some(false);
            }
            256 => return Some(true),
            _ => {
                let result = LITLEN_RESULTS[usize::from(sym)];
                let extra = result & 0xff;
                let length = (result >> 16) as usize + bits.peek(extra) as usize;
                bits.consume(extra);
                length
            }
        }
    } else {
        bits.consume(u32::from(total - SPLIT));
        step.length(buf, total)
    };
    let mut entry = s.offset[(bits.buf() & mask(OFFSET_TABLEBITS)) as usize];
    if entry & EXCEPTIONAL != 0 {
        bits.consume(OFFSET_TABLEBITS);
        entry = s.offset[subtable_index(entry, bits.buf())];
    }
    let offset = (entry >> 16) as usize + extra_bits(entry, bits.buf());
    bits.consume_entry(entry);
    copy_checked(out, pos, offset, length)?;
    Some(false)
}

fn copy_checked(out: &mut [u8], pos: &mut usize, offset: usize, length: usize) -> Option<()> {
    if offset > *pos || length > out.len() - *pos {
        return None;
    }
    copy_match(out, *pos, offset, length);
    *pos += length;
    Some(())
}

/// The symbol whose codeword `buf` starts with, and its length: a canonical decode, for the
/// codewords the table has no entry for.
#[inline(always)]
fn long_codeword(s: &Steps, buf: u64) -> Option<(u16, u32)> {
    let code = u32::from((buf as u16).reverse_bits()) >> 1;
    for len in 1..=MAX_CODEWORD_LEN {
        let l = len as usize;
        let n = (code >> (MAX_CODEWORD_LEN - len)).wrapping_sub(s.first_code[l]);
        if n < s.first_place[l + 1] - s.first_place[l] {
            return Some((s.sorted[(s.first_place[l] + n) as usize], len));
        }
    }
    None
}

/// Decodes entries while one iteration's worst case fits in both buffers, up to one that says
/// nothing, which it leaves for [`careful`].
///
/// # Safety
///
/// The CPU must have BMI2 and AVX2. More than [`FAST_READ`] bytes of input and
/// [`FAST_WRITTEN`] of output must be left, and more than `AWAY + 1` bytes written.
#[target_feature(enable = "bmi2,avx2")]
#[inline(never)]
unsafe fn fast(s: &Steps, bits: &mut Bits<'_>, out: &mut [u8], pos: &mut usize) -> Option<()> {
    let (data, in_pos, buf, left) = bits.fast_state();
    let index_mask = mask(s.bits);
    debug_assert!(s.bits <= MAX_BITS);
    // SAFETY: the loop's condition keeps `b.next` at least `FAST_READ` bytes from the end of the
    // input and `dst` at least `FAST_WRITTEN` from the end of the output at the start of each
    // iteration, which reads one word and writes at most that much. Indices are masked to
    // the tables' size. A copy starts at most `dst - base` back: checked for matches, and
    // literal steps copy from `AWAY` or one more back, which the caller has written.
    unsafe {
        let base = out.as_mut_ptr();
        let mut dst = base.add(*pos);
        let out_all = base.add(out.len());
        let out_end = base.add(out.len() - FAST_WRITTEN);
        let in_end = data.as_ptr().add(data.len() - FAST_READ);
        let mut b = FastBits {
            next: data.as_ptr().add(in_pos),
            buf,
            left,
        };
        b.refill();
        let mut at = (b.buf & index_mask) as usize;
        let mut total = *s.totals.get_unchecked(at);

        // Applies the whole step at `at`. The next lookup comes first: everything waits for it.
        macro_rules! whole {
            () => {{
                let step = *s.steps.get_unchecked(at);
                let distance = step.distance(b.buf, total);
                b.consume(u32::from(total));
                at = (b.buf & index_mask) as usize;
                total = *s.totals.get_unchecked(at);
                if distance > dst.offset_from_unsigned(base) {
                    return None;
                }
                dst.cast::<u16>().write_unaligned((step.0 as u16).to_le());
                let to = dst.add(step.count());
                copy32(to.sub(distance), to);
                dst = to.add(step.run());
            }};
        }

        while b.next <= in_end && dst <= out_end {
            b.refill();
            if total < SPLIT {
                whole!();
                if total < SPLIT {
                    whole!();
                }
                continue;
            }
            if total == SPLIT {
                break;
            }
            let length = s.steps.get_unchecked(at).length(b.buf, total);
            if length + super::FAST_COPY_SLACK > out_all.offset_from_unsigned(dst) {
                break;
            }
            b.consume(u32::from(total - SPLIT));
            let mut entry = *s
                .offset
                .get_unchecked((b.buf & mask(OFFSET_TABLEBITS)) as usize);
            if entry & EXCEPTIONAL != 0 {
                b.consume(OFFSET_TABLEBITS);
                entry = s.offset[subtable_index(entry, b.buf)];
            }
            let offset = (entry >> 16) as usize + super::fast_extra_bits::<true>(entry, b.buf);
            b.consume(entry);
            at = (b.buf & index_mask) as usize;
            total = *s.totals.get_unchecked(at);
            if offset > dst.offset_from_unsigned(base) {
                return None;
            }
            copy_vectors(dst, offset, length);
            dst = dst.add(length);
        }
        bits.set_fast_state(
            b.next.offset_from_unsigned(data.as_ptr()),
            b.buf,
            u32::from(b.left as u8),
        );
        *pos = dst.offset_from_unsigned(base);
    }
    Some(())
}

/// Copies 32 bytes, all loaded before any is stored.
///
/// # Safety
///
/// The CPU must have AVX2; 32 bytes must be readable at `src` and writable at `dst`.
#[inline(always)]
unsafe fn copy32(src: *const u8, dst: *mut u8) {
    use std::arch::x86_64::{_mm256_loadu_si256, _mm256_storeu_si256};
    // SAFETY: as the caller promises.
    unsafe { _mm256_storeu_si256(dst.cast(), _mm256_loadu_si256(src.cast())) }
}

/// A literal/length code's symbols in codeword order.
struct Sorted {
    /// `start[len]..start[len + 1]` are the places of the symbols of `len` bits, the unused
    /// ones first. The literals come first in each: up to `lit_end[len]`.
    start: [usize; 17],
    lit_end: [usize; 16],
    syms: [u16; NUM_LITLEN_SYMS],
    first_code: [u32; 16],
}

/// Sorts a literal/length code's symbols, or returns `None` unless the code is complete.
///
/// As in [`table::build`], neighbouring symbols often share a length, so four quarters of the
/// literals are counted and placed side by side, each with its own counters.
#[inline(always)]
fn sort(lens: &[u8]) -> Option<Sorted> {
    let (lits, others) = lens.split_first_chunk::<256>()?;
    let mut counts = [[0u32; 16]; 5];
    for i in 0..64 {
        for q in 0..4 {
            counts[q][usize::from(lits[64 * q + i] & 15)] += 1;
        }
    }
    for &len in others {
        counts[4][usize::from(len & 15)] += 1;
    }
    let mut r = Sorted {
        start: [0; 17],
        lit_end: [0; 16],
        syms: [0; NUM_LITLEN_SYMS],
        first_code: [0; 16],
    };
    let mut next = [[0u32; 16]; 5];
    let (mut place, mut code) = (0, 0);
    for len in 0..16 {
        r.start[len] = place as usize;
        for (next, counts) in next.iter_mut().zip(&counts) {
            next[len] = place;
            place += counts[len];
        }
        r.lit_end[len] = next[4][len] as usize;
        if len > 0 {
            code <<= 1;
            r.first_code[len] = code;
            code += place - r.start[len] as u32;
        }
    }
    r.start[16] = place as usize;
    // Each length's codewords at most double the excess of the last, so this can't wrap: the
    // sum is at most 288 << 14.
    if code != 1 << 15 {
        return None;
    }
    for i in 0..64 {
        for (q, next) in next[..4].iter_mut().enumerate() {
            let sym = 64 * q + i;
            let slot = &mut next[usize::from(lits[sym] & 15)];
            r.syms[*slot as usize] = sym as u16;
            *slot += 1;
        }
    }
    for (i, &len) in others.iter().enumerate() {
        let slot = &mut next[4][usize::from(len & 15)];
        r.syms[*slot as usize] = 256 + i as u16;
        *slot += 1;
    }
    Some(r)
}

/// Copies the first `half` entries to the `half` after them. It may also write some after
/// those, which the next doubling writes again, or, with all of them written, none.
///
/// # Safety
///
/// The CPU must have AVX2, and `half` must be a power of two of at most half the entries.
#[inline(always)]
unsafe fn double(steps: &mut [Step; MAX_ENTRIES], totals: &mut [u8; MAX_ENTRIES], half: usize) {
    use std::arch::x86_64::{__m256i, _mm256_loadu_si256, _mm256_storeu_si256};
    const CHUNK: usize = 32;
    debug_assert!(half.is_power_of_two() && 2 * half <= MAX_ENTRIES);
    let (steps, totals) = (steps.as_mut_ptr(), totals.as_mut_ptr());
    let mut i = 0;
    // SAFETY: each turn reads `CHUNK` entries from `i` and writes them from `half + i`. For
    // `half >= CHUNK` both end by `2 * half`; below, the one turn ends by `2 * CHUNK`. Loading
    // the whole chunk before storing it keeps the first `half` right where the two overlap.
    unsafe {
        loop {
            let from = steps.add(i).cast::<__m256i>();
            let to = steps.add(half + i).cast::<__m256i>();
            let chunk: [__m256i; CHUNK / 8] =
                std::array::from_fn(|k| _mm256_loadu_si256(from.add(k)));
            let sizes = _mm256_loadu_si256(totals.add(i).cast());
            for (k, &eight) in chunk.iter().enumerate() {
                _mm256_storeu_si256(to.add(k), eight);
            }
            _mm256_storeu_si256(totals.add(half + i).cast(), sizes);
            i += CHUNK;
            if i >= half {
                break;
            }
        }
    }
}

/// The `len`-bit codeword `code` with its bits in reverse, DEFLATE's order.
#[inline(always)]
fn reversed(code: u32, len: u32) -> u32 {
    u32::from((code as u16).reverse_bits()) >> (16 - len)
}

/// Builds the tables, or returns `None` for a code that the ordinary decoder has to judge.
#[target_feature(enable = "bmi2,avx2")]
#[inline(never)]
fn build(s: &mut Steps, litlen: &[u8], offset: &[u8], most: u32) -> Option<()> {
    let lits = sort(litlen)?;
    let mut scratch = [0; NUM_LITLEN_SYMS];
    table::build(
        &mut s.offset,
        offset,
        &OFFSET_RESULTS,
        TableBits::Fixed(OFFSET_TABLEBITS),
        MAX_CODEWORD_LEN,
        &mut scratch,
        Pairs::None,
    )?;
    s.sorted = lits.syms;
    s.first_code = lits.first_code;
    for (place, &start) in s.first_place.iter_mut().zip(&lits.start) {
        *place = start as u32;
    }
    s.bits = most;

    // The offsets in codeword order, each as the step of a match of length 0 whose length
    // takes no bits: a run's own step added to it is the step of the two.
    let mut counts = [0u8; 16];
    for &len in offset {
        counts[usize::from(len & 15)] += 1;
    }
    let mut back_start = [0u8; 17];
    let mut back_code = [0u32; 16];
    // Bit `31 - len` for each length that has codewords.
    let mut back_lens = 0u32;
    let mut code = 0;
    for len in 1..16 {
        code <<= 1;
        back_code[len] = code;
        code += u32::from(counts[len]);
        back_start[len + 1] = back_start[len] + counts[len];
        back_lens |= u32::from(counts[len] != 0) << (31 - len);
    }
    // An incomplete offset code still decodes, by the table above, but isn't fused into steps.
    if code != 1 << 15 {
        back_lens = 0;
    }
    let mut backs = [Back {
        step: 0,
        rev: 0,
        base: u16::MAX,
        total: 0,
    }; NUM_OFFSET_SYMS];
    let mut next = back_start;
    for (sym, &len) in offset.iter().enumerate() {
        let len = usize::from(len & 15);
        if len == 0 || len >= most as usize {
            continue;
        }
        let place = usize::from(next[len]);
        next[len] += 1;
        // The two symbols that the format doesn't have aren't fused.
        let base = if sym < 30 {
            OFFSET_RESULTS[sym] >> 16
        } else {
            0
        };
        let extra = OFFSET_RESULTS[sym] & 0xff;
        let n = (place - usize::from(back_start[len])) as u32;
        backs[place] = Back {
            step: (sym as u32) << 16 | (len as u32) << 28,
            rev: reversed(back_code[len] + n, len as u32) as u16,
            base: base as u16,
            total: len as u8 + extra as u8,
        };
    }

    let (steps, totals) = (&mut s.steps, &mut s.totals);
    const MASK: usize = MAX_ENTRIES - 1;
    totals[0] = SPLIT;
    let mut revs = [0u16; NUM_LITLEN_SYMS];
    // Bit `len`, and bit `31 - len`, for each length that has literals.
    let (mut lit_lens, mut lit_lens_back) = (0u32, 0u32);
    // The lengths short enough for a step, by the bits that spell them, extra bits included.
    let mut runs = [[Run { word: 0, bytes: 0 }; RUNS_ROOM]; MAX_BITS as usize + 3];
    let mut num_runs = [0u8; MAX_BITS as usize + 3];
    let mut run_lens = 0u32;
    for bits in 1..=most {
        // One more index bit, which no entry so far depends on.
        let b = bits as usize;
        let half = 1 << (b - 1);
        // SAFETY: `half` is at most half the tables' size, and at least 32 or `CHUNK` entries
        // are there past it; the function has AVX2.
        unsafe { double(steps, totals, half) };

        let mut code = lits.first_code[b];
        let literals = lits.start[b]..lits.lit_end[b];
        for (slot, &sym) in revs[literals.clone()].iter_mut().zip(&lits.syms[literals]) {
            let rev = reversed(code, bits);
            code += 1;
            *slot = rev as u16;
            steps[rev as usize & MASK] = Step::literals(sym, 1, bits);
            totals[rev as usize & MASK] = bits as u8;
        }
        let has = u32::from(lits.start[b] != lits.lit_end[b]);
        lit_lens |= has << bits;
        lit_lens_back |= has << (31 - bits);
        for place in lits.lit_end[b]..lits.start[b + 1] {
            let rev = reversed(code, bits);
            code += 1;
            let sym = usize::from(lits.syms[place]);
            // The end of the block keeps `SPLIT`, which each slot has until a codeword takes it.
            if sym == 256 {
                continue;
            }
            let (base, extra) = (LITLEN_RESULTS[sym] >> 16, LITLEN_RESULTS[sym] & 0xff);
            steps[rev as usize & MASK] = Step(base | bits << 28);
            totals[rev as usize & MASK] = SPLIT + (bits + extra) as u8;
            if sym <= LAST_SHORT {
                // Up to four lengths, all written, and as many counted as there are.
                let spelled = (bits + extra) as usize;
                let at = usize::from(num_runs[spelled]);
                for e in 0..4 {
                    runs[spelled][at + e] = Run {
                        word: (rev | (e as u32) << bits) as u16,
                        bytes: (base + e as u32) as u8,
                    };
                }
                const _: () = assert!(MAX_RUN == (LITLEN_RESULTS[LAST_SHORT] >> 16) as usize);
                let n = if sym == LAST_SHORT { 1 } else { 1 << extra };
                num_runs[spelled] += n;
                run_lens |= 1 << spelled;
            }
        }

        // Pairs of literals that take `bits` bits together, for each split of those bits that
        // has any.
        let mut splits = lit_lens & lit_lens_back >> (31 - bits);
        while splits != 0 {
            let a = splits.trailing_zeros() as usize;
            splits &= splits - 1;
            let firsts = lits.start[a]..lits.lit_end[a];
            let seconds = lits.start[b - a]..lits.lit_end[b - a];
            for (&rev2, &sym2) in revs[seconds.clone()].iter().zip(&lits.syms[seconds]) {
                let high = usize::from(rev2) << a;
                for (&rev1, &sym1) in revs[firsts.clone()].iter().zip(&lits.syms[firsts.clone()]) {
                    let at = (high | usize::from(rev1)) & MASK;
                    steps[at] = Step::literals(sym2 << 8 | sym1, 2, bits);
                    totals[at] = bits as u8;
                }
            }
        }

        // Short matches whose length, its extra bits and the offset's codeword do. A match
        // that may overlap itself is not a step: its copy is not one load.
        let mut splits = run_lens & back_lens >> (31 - bits);
        while splits != 0 {
            let a = splits.trailing_zeros() as usize;
            splits &= splits - 1;
            let back = usize::from(back_start[b - a])..usize::from(back_start[b - a + 1]);
            for run in &runs[a][..usize::from(num_runs[a])] {
                let own = u32::from(run.bytes) << 21 | (a as u32) << 28;
                for back in backs[back.clone()].iter().rev() {
                    if back.base < u16::from(run.bytes) {
                        // Offsets only get shorter from here, except after the two symbols
                        // that the format doesn't have, which come last.
                        if back.base == 0 {
                            continue;
                        }
                        break;
                    }
                    let at = (usize::from(run.word) | usize::from(back.rev) << a) & MASK;
                    steps[at] = Step(back.step + own);
                    totals[at] = back.total + a as u8;
                }
            }
        }
    }
    Some(())
}

/// A length of at most [`MAX_RUN`] and the bits that spell it, extra bits included.
#[derive(Clone, Copy)]
struct Run {
    word: u16,
    bytes: u8,
}

/// The last length symbol with a length of at most [`MAX_RUN`]: it stands for 31 to 34.
const LAST_SHORT: usize = 272;

/// Room for every [`Run`] spelled in as many bits, and the unused ones written after them.
const RUNS_ROOM: usize = 40;

/// An offset symbol, as [`build`] fuses it with a run.
#[derive(Clone, Copy)]
struct Back {
    step: u32,
    rev: u16,
    base: u16,
    total: u8,
}

#[cfg(test)]
mod tests {
    use super::*;

    /// The rest of the tests can't tell a stream that this decoder gave up on, since the
    /// ordinary one then decodes it. It must not give up on valid ones, of any kind of data.
    #[test]
    fn decodes_every_valid_stream_itself() {
        if !available() {
            return;
        }
        let mut t = Tables::try_new().unwrap();
        let mut s = Steps::try_new().unwrap();
        let mut seed = 0x9e37_79b9_7f4a_7c15u64;
        let mut next = move || {
            seed ^= seed << 13;
            seed ^= seed >> 7;
            seed ^= seed << 17;
            seed
        };
        for len in [0usize, 1, 50, 129, 130, 131, 400, 5000, 65_280, 200_000] {
            for kind in 0..6 {
                let mut data: Vec<u8> = Vec::with_capacity(len + 300);
                while data.len() < len {
                    let r = next();
                    match kind {
                        0 => data.push(r as u8),
                        1 => data.push(b"ACGT"[(r & 3) as usize]),
                        // Skewed, for codewords longer than the table's index.
                        2 => data.push(r.trailing_zeros() as u8 * 5 + (r >> 62) as u8),
                        3 => data.push(0),
                        // Literals between matches of every length and many distances.
                        _ => {
                            let far = (r >> 8) as usize % if kind == 4 { 40 } else { 32_768 } + 1;
                            for _ in 0..(r >> 40) % 9 {
                                data.push((next() % 90) as u8);
                            }
                            if far <= data.len() {
                                for _ in 0..3 + (r >> 50) as usize % 256 {
                                    data.push(data[data.len() - far]);
                                }
                            }
                        }
                    }
                }
                data.truncate(len);
                for level in [0, 1, 6, 9, 12] {
                    let mut c = libdeflater::Compressor::new(
                        libdeflater::CompressionLvl::new(level).unwrap(),
                    );
                    let mut z = vec![0; c.deflate_compress_bound(len)];
                    let n = c.deflate_compress(&data, &mut z).unwrap();
                    let mut out = vec![0xaa; len];
                    // SAFETY: it is available.
                    let done = unsafe { inflate(&mut t, &mut s, &z[..n], &mut out) };
                    let want = Inflated {
                        consumed: n,
                        written: len,
                    };
                    assert_eq!(done, Some(want), "kind {kind} length {len} level {level}");
                    assert!(
                        out == data,
                        "kind {kind} length {len} level {level}: output"
                    );
                }
            }
        }
    }
}
