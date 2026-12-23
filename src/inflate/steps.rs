//! An x86-64 decoder whose common table entries are all applied by the same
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

mod build;

use self::build::Sorted;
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

/// The most bits that index the main table, and the fewest.
const MAX_BITS: u32 = 12;
const LEAST_BITS: u32 = 9;
const MAX_ENTRIES: usize = 1 << MAX_BITS;

/// In [`Steps::totals`]: with a length's total bits added, a length whose offset is looked
/// up separately. Alone, an entry that says nothing: the end of the block, or a codeword
/// longer than the table's index.
const SPLIT: u8 = 128;

/// The longest match that is one step.
const MAX_RUN: usize = 31;

/// The bytes a step copies.
const COPY: usize = 32;

/// How far ahead a literal step copies from, to no effect: past what the last few steps wrote.
/// The load would have to wait for stores that it overlaps.
const AHEAD: usize = 64;

/// The most output one whole step writes past where it starts.
const STEP_SLACK: usize = 2 + COPY;
const _: () = assert!(AHEAD >= COPY && FAST_WRITTEN >= 2 * STEP_SLACK);

/// The room in the output that one iteration of the fast loop needs from where it starts: two
/// whole steps, the second of which may copy from ahead. A match looked up in two parts checks
/// its own room.
const FAST_WRITTEN: usize = 2 + MAX_RUN + 2 + AHEAD + COPY;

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
/// - bits 21-22: how many literals.
/// - bits 23-26: the bits of the codewords, which the extra bits follow.
/// - bits 27-31: the bytes to copy.
///
/// Half the size of a layout with the offset's base and mask in it, which is worth more than
/// the lookup of the base: the table shares the L1 cache with the output.
#[derive(Clone, Copy, Debug, Eq, PartialEq)]
struct Step(u32);

const SYM_SHIFT: u32 = 16;
const COUNT_SHIFT: u32 = 21;
const BITS_SHIFT: u32 = 23;
const RUN_SHIFT: u32 = 27;

/// An offset "symbol" whose base stands for [`AHEAD`].
const NO_OFFSET: u32 = 30;

/// The offset "symbol" of a [`SPLIT`] entry, in place: its run is the number of extra bits.
const UNFUSED: u32 = 31 << SYM_SHIFT;

/// The offsets' bases by symbol. The last can't come up in a whole step: [`build()`] fuses
/// neither 30 nor 31.
static OFFSET_BASES: [i16; 32] = {
    let mut bases = [-(AHEAD as i16); 32];
    let mut sym = 0;
    while sym < 30 {
        bases[sym] = (OFFSET_RESULTS[sym] >> 16) as i16;
        sym += 1;
    }
    bases
};

impl Step {
    #[inline(always)]
    fn count(self) -> usize {
        (self.0 >> COUNT_SHIFT & 3) as usize
    }

    #[inline(always)]
    fn run(self) -> usize {
        (self.0 >> RUN_SHIFT) as usize
    }

    /// The value of the extra bits, of the `total` bits at the start of `buf`.
    #[inline(always)]
    fn extra(self, buf: u64, total: u8) -> usize {
        ((buf & mask(u32::from(total & 63))) >> (self.0 >> BITS_SHIFT & 15)) as usize
    }

    #[inline(always)]
    fn distance(self, buf: u64, total: u8) -> usize {
        (OFFSET_RESULTS[(self.0 >> SYM_SHIFT & 31) as usize] >> 16) as usize
            + self.extra(buf, total)
    }

    /// [`distance`](Self::distance) for a whole step, so with `total` under 64.
    #[inline(always)]
    fn whole_distance(self, bases: &[i16; 32], buf: u64, total: u8) -> isize {
        // SAFETY: only called in functions with BMI2.
        let low = unsafe { std::arch::x86_64::_bzhi_u64(buf, u32::from(total)) };
        isize::from(bases[(self.0 >> SYM_SHIFT & 31) as usize])
            + (low >> (self.0 >> BITS_SHIFT & 15)) as isize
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
    /// [`OFFSET_BASES`], next to the rest so that the loop needs one pointer.
    bases: [i16; 32],
    /// The literal/length symbols in codeword order, and for each length the first codeword
    /// and its place there: for codewords longer than the table's index.
    sorted: [u16; NUM_LITLEN_SYMS],
    first_code: [u32; 16],
    first_place: [u32; 17],
    bits: u32,
    /// The block has few matches: `steps` holds entries as [`ENTRY_LITERALS`] says, and `totals`
    /// nothing of use.
    mostly_literals: bool,
    /// The tables are those of the static codes, with this many index bits.
    static_bits: u32,
    scratch: build::Scratch,
}

impl Steps {
    pub(crate) fn try_new() -> Option<Box<Self>> {
        try_box(Self {
            steps: [Step(0); MAX_ENTRIES],
            totals: [0; MAX_ENTRIES],
            offset: [0; OFFSET_ENOUGH],
            bases: OFFSET_BASES,
            sorted: [0; NUM_LITLEN_SYMS],
            first_code: [0; 16],
            first_place: [0; 17],
            bits: 0,
            mostly_literals: false,
            static_bits: 0,
            scratch: build::Scratch::new(),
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
        0..500 => LEAST_BITS,
        500..1500 => 10,
        1500..6000 => 11,
        _ => MAX_BITS,
    }
}

/// Decodes the rest of a Huffman block.
#[inline(always)]
fn block(s: &Steps, bits: &mut Bits<'_>, out: &mut [u8], pos: &mut usize) -> Option<()> {
    if s.mostly_literals {
        return literal_block(s, bits, out, pos);
    }
    loop {
        let (data, in_pos, _, _) = bits.fast_state();
        if data.len() - in_pos > FAST_READ && *pos < out.len().saturating_sub(FAST_WRITTEN) {
            // SAFETY: `inflate` requires the features, and the room was just checked.
            unsafe { fast(s, bits, out, pos)? };
        }
        if careful(s, bits, out, pos)? {
            return Some(());
        }
    }
}

/// [`block`] for one that is mostly literals.
#[inline(always)]
fn literal_block(s: &Steps, bits: &mut Bits<'_>, out: &mut [u8], pos: &mut usize) -> Option<()> {
    loop {
        let (data, in_pos, _, _) = bits.fast_state();
        if data.len() - in_pos > FAST_READ && *pos < out.len().saturating_sub(LITERALS_WRITTEN) {
            // SAFETY: `inflate` requires the features, and the room was just checked.
            unsafe { fast_literals(s, bits, out, pos)? };
        }
        bits.refill().ok()?;
        let (sym, len) = long_codeword(s, bits.buf())?;
        bits.consume(len);
        if careful_symbol(s, bits, out, pos, sym)? {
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
    if total == SPLIT {
        let (sym, len) = long_codeword(s, buf)?;
        bits.consume(len);
        return careful_symbol(s, bits, out, pos, sym);
    }
    bits.consume(u32::from(total - SPLIT));
    careful_match(s, bits, out, pos, step.length(buf, total))
}

/// The rest of a symbol whose codeword is consumed. Returns whether it was the end of the block.
#[inline(always)]
fn careful_symbol(
    s: &Steps,
    bits: &mut Bits<'_>,
    out: &mut [u8],
    pos: &mut usize,
    sym: u16,
) -> Option<bool> {
    match sym {
        0..256 => {
            *out.get_mut(*pos)? = sym as u8;
            *pos += 1;
            Some(false)
        }
        256 => Some(true),
        _ => {
            let result = LITLEN_RESULTS[usize::from(sym)];
            let extra = result & 0xff;
            let length = (result >> 16) as usize + bits.peek(extra) as usize;
            bits.consume(extra);
            careful_match(s, bits, out, pos, length)
        }
    }
}

/// The rest of a match whose length is consumed.
#[inline(always)]
fn careful_match(
    s: &Steps,
    bits: &mut Bits<'_>,
    out: &mut [u8],
    pos: &mut usize,
    length: usize,
) -> Option<bool> {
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
/// [`FAST_WRITTEN`] of output must be left.
#[target_feature(enable = "bmi2,avx2")]
#[inline(never)]
unsafe fn fast(s: &Steps, bits: &mut Bits<'_>, out: &mut [u8], pos: &mut usize) -> Option<()> {
    let (data, in_pos, buf, left) = bits.fast_state();
    let index_mask = mask(s.bits);
    debug_assert!(s.bits <= MAX_BITS);
    // SAFETY: the loop's condition keeps `b.next` at least `FAST_READ` bytes from the end of the
    // input and `at_out` at least `FAST_WRITTEN` from the end of the output at the start of each
    // iteration, which reads one word and writes at most that much. Indices are masked to
    // the tables' size. A copy starts at most `at_out` back: checked for matches, and
    // literal steps copy from ahead, in the room that the condition leaves.
    unsafe {
        let base = out.as_mut_ptr();
        // Positions, not pointers: a distance is then compared with one instruction.
        let mut at_out = *pos;
        let out_end = out.len() - FAST_WRITTEN;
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
                let distance = step.whole_distance(&s.bases, b.buf, total);
                b.consume(u32::from(total));
                at = (b.buf & index_mask) as usize;
                total = *s.totals.get_unchecked(at);
                if distance > at_out as isize {
                    return None;
                }
                base.add(at_out)
                    .cast::<u16>()
                    .write_unaligned((step.0 as u16).to_le());
                let to = at_out + step.count();
                copy32(base.offset(to as isize - distance), base.add(to));
                at_out = to + step.run();
            }};
        }

        while b.next <= in_end && at_out <= out_end {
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
            if length + super::FAST_COPY_SLACK > out.len() - at_out {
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
            if offset > at_out {
                return None;
            }
            copy_vectors(base.add(at_out), offset, length);
            at_out += length;
        }
        bits.set_fast_state(b.next.offset_from_unsigned(data.as_ptr()), b.buf, b.left());
        *pos = at_out;
    }
    Some(())
}

/// What an entry does in a block that is mostly literals, whose loop branches on whether it is
/// literals or a match, since it is nearly always the first.
///
/// - bits 0-5: the bits it takes.
/// - bits 6-7: how many literals. With none, it is a length, or 0: the end of the block, or a
///   codeword longer than the table's index.
/// - bits 8-31: the literals. For a length, bits 8-15 are the codeword's bits, which the extra
///   bits follow, and bits 16-31 the base.
const ENTRY_LITERALS: u32 = 3 << 6;

/// The most output that an iteration of [`fast_literals`] writes past where it starts, but for a
/// match, which checks its own room: four times three literals, and a byte more.
const LITERALS_WRITTEN: usize = 4 * 3 + 1;

// Four entries, or a match, take no more than a refill, and leave enough for the next lookup.
const _: () = assert!(4 * MAX_BITS <= CONSUMABLE && 64 - 4 * MAX_BITS >= MAX_BITS);

/// [`fast`] for a block that is mostly literals.
///
/// # Safety
///
/// The CPU must have BMI2 and AVX2. More than [`FAST_READ`] bytes of input and
/// [`LITERALS_WRITTEN`] of output must be left.
#[target_feature(enable = "bmi2,avx2")]
#[inline(never)]
unsafe fn fast_literals(
    s: &Steps,
    bits: &mut Bits<'_>,
    out: &mut [u8],
    pos: &mut usize,
) -> Option<()> {
    let (data, in_pos, buf, left) = bits.fast_state();
    let index_mask = mask(s.bits);
    debug_assert!(s.bits <= MAX_BITS);
    // SAFETY: as in `fast`: an iteration reads one word and writes at most `LITERALS_WRITTEN`
    // bytes, and the loop's condition leaves room for both. A match checks its own room and
    // how far back it starts.
    unsafe {
        let base = out.as_mut_ptr();
        let mut at_out = *pos;
        let out_end = out.len() - LITERALS_WRITTEN;
        let in_end = data.as_ptr().add(data.len() - FAST_READ);
        let mut b = FastBits {
            next: data.as_ptr().add(in_pos),
            buf,
            left,
        };
        b.refill();
        let look_up = |buf: u64| s.steps.get_unchecked((buf & index_mask) as usize).0;
        let mut entry = look_up(b.buf);

        macro_rules! literals {
            () => {{
                let some = entry;
                // Only the low six bits of the count matter until the end, and the rest of the
                // entry changes none of them.
                b.buf >>= some & 63;
                b.left = b.left.wrapping_sub(some);
                entry = look_up(b.buf);
                base.add(at_out)
                    .cast::<u32>()
                    .write_unaligned((some >> 8).to_le());
                at_out += (some as u8 >> 6) as usize;
            }};
        }

        while b.next <= in_end && at_out <= out_end {
            b.refill();
            if entry & ENTRY_LITERALS != 0 {
                literals!();
                if entry & ENTRY_LITERALS != 0 {
                    literals!();
                    if entry & ENTRY_LITERALS != 0 {
                        literals!();
                        if entry & ENTRY_LITERALS != 0 {
                            literals!();
                        }
                    }
                }
                continue;
            }
            if entry == 0 {
                break;
            }
            let extra = (b.buf & mask(entry & 63)) >> (entry >> 8 & 63);
            let length = (entry >> 16) as usize + extra as usize;
            if length + super::FAST_COPY_SLACK > out.len() - at_out {
                break;
            }
            b.consume(entry & 63);
            let mut back = *s
                .offset
                .get_unchecked((b.buf & mask(OFFSET_TABLEBITS)) as usize);
            if back & EXCEPTIONAL != 0 {
                b.consume(OFFSET_TABLEBITS);
                back = s.offset[subtable_index(back, b.buf)];
            }
            let offset = (back >> 16) as usize + super::fast_extra_bits::<true>(back, b.buf);
            b.consume(back);
            entry = look_up(b.buf);
            if offset > at_out {
                return None;
            }
            copy_vectors(base.add(at_out), offset, length);
            at_out += length;
        }
        bits.set_fast_state(
            b.next.offset_from_unsigned(data.as_ptr()),
            b.buf,
            b.left & 63,
        );
        *pos = at_out;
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
    // How much of the codespace the lengths have is about how often they occur.
    let lengths: u32 = (1..16)
        .map(|len| ((lits.start[len + 1] - lits.lit_end[len]) as u32) << (15 - len))
        .sum();
    s.mostly_literals = lengths < FEW_LENGTHS;
    let bits = if s.mostly_literals {
        // The block ends once, so the length of that codeword tells about how many symbols it
        // has. A small one doesn't repay a large table.
        most.min(u32::from(litlen[256]).clamp(LEAST_BITS, MAX_BITS))
    } else {
        most
    };
    s.bits = bits;
    if s.mostly_literals {
        build::literals(&mut s.scratch, &mut s.steps, &lits, bits);
    } else {
        // An incomplete offset code still decodes, by the table above, but isn't fused.
        let offsets = build::Offsets::new(offset);
        build::steps(
            &mut s.scratch,
            &mut s.steps,
            &mut s.totals,
            &lits,
            offsets.as_ref(),
            bits,
        );
    }
    Some(())
}

/// A block is mostly literals when the codewords for lengths, and for its end, start fewer than
/// this many of the 32,768 values of 15 bits: when they are under 7% of its symbols, or so.
const FEW_LENGTHS: u32 = 32_768 * 7 / 100;

/// The last length symbol with a length of at most [`MAX_RUN`]: it stands for 31 to 34.
const LAST_SHORT: usize = 272;
const _: () = assert!(MAX_RUN == (LITLEN_RESULTS[LAST_SHORT] >> 16) as usize);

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
        let mut mostly_literals = 0;
        for len in [0usize, 1, 50, 129, 130, 131, 400, 5000, 65_280, 200_000] {
            for kind in 0..8 {
                let mut data: Vec<u8> = Vec::with_capacity(len + 300);
                while data.len() < len {
                    let r = next();
                    match kind {
                        0 => data.push(r as u8),
                        1 => data.push(b"ACGT"[(r & 3) as usize]),
                        // Skewed, for codewords longer than the table's index.
                        2 => data.push(r.trailing_zeros() as u8 * 5 + (r >> 62) as u8),
                        3 => data.push(0),
                        // Mostly literals, from few and from many with a long tail, and a match
                        // here and there.
                        6 | 7 => {
                            for _ in 0..200 + (r >> 40) % 2000 {
                                let r = next();
                                data.push(if kind == 6 {
                                    b"!5:?IS"[(r % 36).isqrt() as usize]
                                } else {
                                    (r.trailing_zeros().min(20) * 7 + 40) as u8 + (r >> 61) as u8
                                });
                            }
                            let far = 1 + (r >> 8) as usize % data.len().min(32_768);
                            for _ in 0..3 + (r >> 50) as usize % 256 {
                                data.push(data[data.len() - far]);
                            }
                        }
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
                    mostly_literals += usize::from(s.mostly_literals);
                    assert!(
                        out == data,
                        "kind {kind} length {len} level {level}: output"
                    );
                }
            }
        }
        assert!(mostly_literals > 20, "{mostly_literals} streams ended so");
    }
}
