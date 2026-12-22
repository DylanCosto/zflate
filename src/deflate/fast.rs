//! An experimental, faster level 1 for inputs up to [`SMALL_INPUT_MAX`] bytes, such as BGZF
//! blocks.
//!
//! The ordinary parsers decide one thing at a time, and on BAM data the CPU mispredicts most of
//! those decisions: whether a match starts here, how long the literal run is, how long the match
//! is. This one splits the work into passes that hardly branch:
//!
//! 1. [`find`](Fast::find): for every position, the latest one with the same four bytes, and a
//!    bitmap of the positions that have one.
//! 2. [`parse`]: the greedy parse (or, with `LAZY`, looking one byte ahead), from the bitmap.
//!    Each step takes up to 8 literals and the match after them with no unpredictable branch.
//!    It is then one long chain of dependent loads, so [`LANES`] chunks of the input are parsed
//!    at the same time, interleaved. Matches reach back across chunks but end with their own.
//! 3. The chunks' symbols are counted, and neighbouring chunks are joined into a block unless
//!    separate codes save enough ([`Fast::blocks`]).
//! 4. [`block`](super::block) writes the tokens, eight at a time with AVX2.
//!
//! ISA-L's igzip gave the ideas of one candidate a hash bucket, of tokens all alike for
//! literals and matches, and of converting them to bits with vectors; the passes, the lanes and
//! the splitting are this module's.
//!
//! The portable and the AVX2 code give the same output.

use crate::alloc::try_boxed_array;

use super::{
    bitstream::BitWriter,
    block::{BlockCoder, Body},
    matchfinder::{HASH_MULTIPLIER, SMALL_INPUT_MAX, lz_extend},
    split::MIN_BLOCK_LENGTH,
    tables::{
        END_OF_BLOCK, FIRST_LEN_SYM, MAX_MATCH_LEN, MIN_MATCH_LEN, NUM_LITERALS, NUM_LITLEN_SYMS,
        NUM_OFFSET_SYMS, length_slot,
    },
};

/// The parse's and the block split's unit.
const CHUNK: usize = 4096;
const NUM_CHUNKS: usize = SMALL_INPUT_MAX.div_ceil(CHUNK);
/// How many chunks are parsed at the same time. More are no faster on Alder Lake.
const LANES: usize = 4;
/// Room past the input for loads that start in it.
const PADDING: usize = 64;
const PADDED: usize = SMALL_INPUT_MAX + 1 + PADDING;
/// The hash table's index bits. With 13, the search is about 10% faster, and the output up to
/// 0.3% larger.
const HASH_ORDER: u32 = 14;
const TABLE_LEN: usize = 1 << HASH_ORDER;
/// The bytes a step compares before it needs a loop.
const COMPARED: usize = 32;
/// The literals a step takes at most.
const RUN: usize = 8;
/// The shortest match taken.
const SHORTEST: usize = 4;
/// What a separate block must save over joining its neighbour, in bits: its header, which the
/// estimate leaves out, and the time to build its codes. Lower is smaller and slower.
const SPLIT_COST: f32 = 1000.0;

/// A literal or a match in 27 bits: the literal, or 253 more than the match's length, in 9
/// bits; the offset's slot in 5, or [`NO_OFFSET`]; the offset's extra bits.
pub(super) type Token = u32;
pub(super) const TOKEN_SYMS: usize = 512;
pub(super) const TOKEN_SLOT_SHIFT: u32 = 9;
pub(super) const TOKEN_EXTRA_SHIFT: u32 = 14;
/// A match's symbol less its length: lengths 3 to 258 follow the literals.
const TOKEN_LEN_BASE: u32 = NUM_LITERALS as u32 - MIN_MATCH_LEN;
/// A literal's slot, one that DEFLATE does not use.
pub(super) const NO_OFFSET: u32 = 30;
const LITERAL: Token = NO_OFFSET << TOKEN_SLOT_SHIFT;

/// Room for a chunk's tokens, at most one a byte, and for a step to write past them.
type Tokens = [Token; CHUNK + RUN];

/// How often each symbol occurs: the literal/length symbols, then the offset symbols.
type Counts = [u32; NUM_LITLEN_SYMS + NUM_OFFSET_SYMS];

/// A parsed chunk.
#[derive(Clone)]
struct Chunk {
    tokens: Tokens,
    len: usize,
    slots: [u32; NUM_OFFSET_SYMS],
}

pub(super) struct Fast {
    lazy: bool,
    /// The input, padded with zeros so that loads near its end stay in the buffer.
    input: Box<[u8; PADDED]>,
    /// The latest position with each hash, below 16 more bits of the hash.
    table: Box<[u32; TABLE_LEN]>,
    /// Each position's offset to its candidate, if its bit in `hits` is set.
    offsets: Box<[u16; PADDED]>,
    hits: Box<[u8; PADDED / 8]>,
    chunks: Box<[Chunk; NUM_CHUNKS]>,
    counts: Box<[Counts; NUM_CHUNKS]>,
    /// A block's tokens, gathered from its chunks.
    tokens: Box<[Token; SMALL_INPUT_MAX + 1]>,
}

impl Fast {
    pub(super) fn try_new(lazy: bool) -> Option<Self> {
        Some(Self {
            lazy,
            input: try_boxed_array(0)?,
            table: try_boxed_array(0)?,
            offsets: try_boxed_array(0)?,
            hits: try_boxed_array(0)?,
            chunks: try_boxed_array(Chunk {
                tokens: [0; CHUNK + RUN],
                len: 0,
                slots: [0; NUM_OFFSET_SYMS],
            })?,
            counts: try_boxed_array([0; NUM_LITLEN_SYMS + NUM_OFFSET_SYMS])?,
            tokens: try_boxed_array(0)?,
        })
    }

    /// Compresses `data`, of 1 to [`SMALL_INPUT_MAX`] bytes.
    pub(super) fn compress(&mut self, coder: &mut BlockCoder, data: &[u8], w: &mut BitWriter<'_>) {
        #[cfg(target_arch = "x86_64")]
        if has_avx2() {
            // SAFETY: the CPU has the features.
            unsafe { self.compress_avx2(coder, data, w) };
            return;
        }
        self.compress_with::<false>(coder, data, w);
    }

    #[cfg(target_arch = "x86_64")]
    #[target_feature(enable = "avx2,bmi1,bmi2,lzcnt")]
    fn compress_avx2(&mut self, coder: &mut BlockCoder, data: &[u8], w: &mut BitWriter<'_>) {
        self.compress_with::<true>(coder, data, w);
    }

    /// With `AVX2`, called only where the CPU has [`has_avx2`]'s features.
    #[inline(always)]
    fn compress_with<const AVX2: bool>(
        &mut self,
        coder: &mut BlockCoder,
        data: &[u8],
        w: &mut BitWriter<'_>,
    ) {
        let len = data.len();
        assert!((1..=SMALL_INPUT_MAX).contains(&len), "{len} bytes");
        self.input[..len].copy_from_slice(data);
        self.input[len..].fill(0);
        self.find::<AVX2>(len);
        let chunks = &mut self.chunks[..len.div_ceil(CHUNK)];
        if self.lazy {
            parse::<true, AVX2>(&self.input, &self.offsets, &self.hits, chunks, len);
        } else {
            parse::<false, AVX2>(&self.input, &self.offsets, &self.hits, chunks, len);
        }
        for (chunk, counts) in chunks.iter().zip(self.counts.iter_mut()) {
            count(chunk, counts);
        }
        self.blocks(coder, data, w);
    }

    /// Finds each position's candidate: the latest position before it with the same hash and
    /// tag, if it is in the window. That is almost always one with the same four bytes; the
    /// parser checks.
    #[inline(always)]
    fn find<const AVX2: bool>(&mut self, len: usize) {
        // An empty entry reads as position 0 with tag 0, which the parser checks as any other.
        self.table.fill(0);
        #[cfg(target_arch = "x86_64")]
        if AVX2 {
            // SAFETY: the caller's: the CPU has AVX2.
            unsafe {
                x86::find(
                    &self.input,
                    &mut self.table,
                    &mut self.offsets,
                    &mut self.hits,
                    len,
                );
            }
        }
        if !AVX2 {
            for base in (0..len).step_by(8) {
                let mut hits = 0;
                for i in 0..8 {
                    let pos = base + i;
                    let word = self.input[pos..].first_chunk().expect("padded");
                    let key = u32::from_le_bytes(*word).wrapping_mul(HASH_MULTIPLIER);
                    let entry = &mut self.table[(key >> (32 - HASH_ORDER)) as usize];
                    let new = key >> (16 - HASH_ORDER) << 16 | pos as u32;
                    // The offset, if the tags are equal. If not, more than any offset: the
                    // position in the table is lower, so nothing is borrowed from the tags.
                    let offset = new.wrapping_sub(*entry);
                    *entry = new;
                    self.offsets[pos] = offset as u16;
                    hits |= u8::from(offset.wrapping_sub(1) < MAX_OFFSET) << i;
                }
                self.hits[base / 8] = hits;
            }
        }
        // No match starts in the last three bytes of a chunk: cut off at its end, it would be
        // too short.
        for chunk in (0..len).step_by(CHUNK) {
            let end = (chunk + CHUNK).min(len);
            for pos in end.saturating_sub(SHORTEST - 1)..end.next_multiple_of(8) {
                self.hits[pos / 8] &= !(1 << (pos % 8));
            }
        }
    }

    /// Joins chunks into blocks, from left to right, wherever separate codes would save less
    /// than [`SPLIT_COST`], and writes the blocks.
    #[inline(always)]
    fn blocks(&mut self, coder: &mut BlockCoder, data: &[u8], w: &mut BitWriter<'_>) {
        let num_chunks = data.len().div_ceil(CHUNK);
        // `compress_bound` allows one stored block's header for this many bytes.
        let mut more_blocks = data.len().div_ceil(MIN_BLOCK_LENGTH) - 1;
        let mut start = 0;
        let mut counts = self.counts[0];
        let mut cost = entropy(&counts);
        for next in 1..=num_chunks {
            let is_last = next == num_chunks;
            if !is_last {
                let separate = entropy(&self.counts[next]);
                let mut joint = counts;
                for (sum, &n) in joint.iter_mut().zip(&self.counts[next]) {
                    *sum += n;
                }
                let joint_cost = entropy(&joint);
                if joint_cost <= cost + separate + SPLIT_COST || more_blocks == 0 {
                    counts = joint;
                    cost = joint_cost;
                    continue;
                }
                more_blocks -= 1;
                cost = separate;
            }
            let mut len = 0;
            for chunk in &self.chunks[start..next] {
                self.tokens[len..len + chunk.len].copy_from_slice(&chunk.tokens[..chunk.len]);
                len += chunk.len;
            }
            let (litlen, offset) = counts.split_at(NUM_LITLEN_SYMS);
            coder.freqs.litlen.copy_from_slice(litlen);
            coder.freqs.offset.copy_from_slice(offset);
            let end = (next * CHUNK).min(data.len());
            coder.finish_block(
                w,
                &data[start * CHUNK..end],
                Body::Tokens(&self.tokens[..len]),
                is_last,
            );
            if is_last || w.overflowed() {
                return;
            }
            start = next;
            counts = self.counts[next];
        }
    }
}

/// The largest offset taken; DEFLATE allows one more.
const MAX_OFFSET: u32 = 32767;

/// Whether the CPU has what the AVX2 build is compiled for.
#[cfg(target_arch = "x86_64")]
pub(super) fn has_avx2() -> bool {
    !cfg!(feature = "force-portable")
        && !cfg!(miri)
        && is_x86_feature_detected!("avx2")
        && is_x86_feature_detected!("bmi1")
        && is_x86_feature_detected!("bmi2")
        && is_x86_feature_detected!("lzcnt")
}

/// A chunk being parsed.
struct Lane<'a> {
    pos: usize,
    end: usize,
    /// Tokens so far.
    len: usize,
    chunk: &'a mut Chunk,
}

/// Parses the `len` bytes of `input` into `chunks`, [`LANES`] at a time.
#[inline(always)]
fn parse<const LAZY: bool, const AVX2: bool>(
    input: &[u8; PADDED],
    offsets: &[u16; PADDED],
    hits: &[u8; PADDED / 8],
    chunks: &mut [Chunk],
    len: usize,
) {
    let step = |lane: &mut Lane<'_>| step::<LAZY, AVX2>(input, offsets, hits, lane);
    let mut waiting = chunks.iter_mut().enumerate().map(|(i, chunk)| {
        chunk.slots.fill(0);
        Lane {
            pos: i * CHUNK,
            end: ((i + 1) * CHUNK).min(len),
            len: 0,
            chunk,
        }
    });
    // Steps the lanes in turn until one finishes. They are locals, which stay in registers;
    // in an array, each step would store and reload its lane.
    macro_rules! step_together {
        ($($lane:ident),+) => {{
            $(let mut $lane = $lane;)+
            while $(($lane.pos < $lane.end))&+ {
                $(step(&mut $lane);)+
            }
            [$(Some($lane)),+]
        }};
    }
    let mut lanes: [Option<Lane<'_>>; LANES] = std::array::from_fn(|_| waiting.next());
    loop {
        // The lanes with a chunk come first.
        lanes = match lanes {
            [Some(a), Some(b), Some(c), Some(d)] => step_together!(a, b, c, d),
            [Some(a), Some(b), Some(c), None] => {
                let [a, b, c] = step_together!(a, b, c);
                [a, b, c, None]
            }
            [Some(a), Some(b), None, None] => {
                let [a, b] = step_together!(a, b);
                [a, b, None, None]
            }
            [Some(a), None, None, None] => {
                let [a] = step_together!(a);
                [a, None, None, None]
            }
            _ => return,
        };
        for lane in &mut lanes {
            if let Some(done) = lane.take_if(|lane| lane.pos >= lane.end) {
                done.chunk.len = done.len;
                *lane = waiting.next();
            }
        }
        lanes.sort_by_key(Option::is_none);
    }
}

/// Takes up to [`RUN`] literals and the match after them, if one starts there. The branches
/// left are rarely taken: a match of [`COMPARED`] bytes or more, and a candidate that shares
/// its hash and tag but not its bytes.
#[inline(always)]
fn step<const LAZY: bool, const AVX2: bool>(
    input: &[u8; PADDED],
    offsets: &[u16; PADDED],
    hits: &[u8; PADDED / 8],
    lane: &mut Lane<'_>,
) {
    // Positions are at most `SMALL_INPUT_MAX`: masks that change nothing, but show the
    // compiler that every load is in bounds.
    const MASK: usize = SMALL_INPUT_MAX;
    let (start, end) = (lane.pos & MASK, lane.end);
    let hits = hits[start / 8..].first_chunk().expect("padded");
    let hits = u32::from_le_bytes(*hits) >> (start % 8);
    let literals: &[u8; RUN] = input[start..].first_chunk().expect("padded");
    // Write all of them, whichever count.
    let first = lane.len & (CHUNK - 1);
    let tokens: &mut [Token; RUN] = lane.chunk.tokens[first..]
        .first_chunk_mut()
        .expect("room for a step");
    write_literals::<AVX2>(literals, tokens);
    let run = (hits | 1 << RUN).trailing_zeros() as usize;
    // A hit at `end` or later is the next chunk's; one before it leaves room for a match.
    let hit = opaque::<AVX2>(usize::from((run < RUN) & (run < end - start)));
    let mut run = run.min(end - start);

    // Without a hit, everything below works on offset 0, and its results are masked away.
    let candidate = |pos: usize, hit: usize| {
        let offset = usize::from(offsets[pos & MASK]) & hit.wrapping_neg();
        let len = common_prefix::<AVX2>(input, pos & MASK, pos.wrapping_sub(offset) & MASK);
        (len & hit.wrapping_neg(), offset)
    };
    let (mut len, mut offset) = candidate(start + run, hit);
    if LAZY {
        // A longer match one byte on is worth another literal, which is written already.
        let hit = hit & (hits >> run >> 1) as usize;
        let (next_len, next_offset) = candidate(start + run + 1, hit);
        let better = next_len > len;
        len = std::hint::select_unpredictable(better, next_len, len);
        offset = std::hint::select_unpredictable(better, next_offset, offset);
        run += usize::from(better);
    }
    let pos = start + run;
    len = len.min(end - pos);
    let miss = 1 - hit;
    let (slot, extra) = slot_and_extra(offset + miss);
    let mut token = (len as u32).wrapping_add(TOKEN_LEN_BASE)
        | slot << TOKEN_SLOT_SHIFT
        | extra << TOKEN_EXTRA_SHIFT;
    lane.chunk.slots[(slot & 31) as usize] += hit as u32;
    // Without a hit, `len` is 0, and this is false.
    if (len + RUN * miss).wrapping_sub(SHORTEST) >= COMPARED - SHORTEST {
        crate::cold_path();
        if len < SHORTEST {
            // Not a match after all: take one literal.
            lane.chunk.slots[(slot & 31) as usize] -= 1;
            token = LITERAL | u32::from(input[pos & MASK]);
            len = 1;
        } else {
            len = extend(input, pos & MASK, offset, end);
            // The symbol is the token's low bits, below the slot.
            token = token >> TOKEN_SLOT_SHIFT << TOKEN_SLOT_SHIFT | (len as u32 + TOKEN_LEN_BASE);
        }
    }
    lane.len += run;
    // Without a hit, this is not a token, and the next step or the chunk's length drops it.
    if let Some(slot) = lane.chunk.tokens.get_mut(lane.len) {
        *slot = token;
    }
    lane.len += hit;
    lane.pos = start + run + len;
}

/// `hit`, 0 or 1, as a value the compiler knows nothing about. Otherwise it sees that most of
/// a step's work is for hits only, and branches on it, however the step is written; that branch
/// is mispredicted so often that it costs more than the work.
#[inline(always)]
fn opaque<const AVX2: bool>(hit: usize) -> usize {
    #[cfg(target_arch = "x86_64")]
    if AVX2 {
        let mut hit = hit;
        // SAFETY: no instructions.
        unsafe {
            std::arch::asm!("/* {0} */", inout(reg) hit, options(pure, nomem, nostack, preserves_flags));
        }
        return hit;
    }
    hit
}

/// Writes the literals as tokens.
#[inline(always)]
fn write_literals<const AVX2: bool>(literals: &[u8; RUN], tokens: &mut [Token; RUN]) {
    #[cfg(target_arch = "x86_64")]
    if AVX2 {
        // SAFETY: the caller's: the CPU has AVX2.
        return unsafe { x86::write_literals(literals, tokens) };
    }
    for (token, &lit) in tokens.iter_mut().zip(literals) {
        *token = LITERAL | u32::from(lit);
    }
}

/// The offset's slot and its extra bits. With `x` one less than the offset, an offset over 4
/// has as many extra bits as `x` has below its top two, and its slot is twice their number
/// plus those two; smaller ones fit the same formula with none.
#[inline(always)]
fn slot_and_extra(offset: usize) -> (u32, u32) {
    let x = offset as u32 - 1;
    let extra_bits = 30 - (x | 2).leading_zeros();
    (
        2 * extra_bits + (x >> extra_bits),
        x & ((1 << extra_bits) - 1),
    )
}

/// How many bytes at `a` and `b` agree, up to [`COMPARED`].
#[inline(always)]
fn common_prefix<const AVX2: bool>(input: &[u8; PADDED], a: usize, b: usize) -> usize {
    let a: &[u8; COMPARED] = input[a..].first_chunk().expect("padded");
    let b: &[u8; COMPARED] = input[b..].first_chunk().expect("padded");
    #[cfg(target_arch = "x86_64")]
    if AVX2 {
        // SAFETY: the caller's: the CPU has AVX2.
        return unsafe { x86::common_prefix(a, b) };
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
    COMPARED
}

/// The length of a match known to be [`COMPARED`] bytes or longer, but for `end`.
#[inline(never)]
fn extend(input: &[u8; PADDED], pos: usize, offset: usize, end: usize) -> usize {
    let max = (end - pos).min(MAX_MATCH_LEN as usize);
    let from = COMPARED.min(max);
    lz_extend(input, pos, pos - offset, from as u32, max as u32) as usize
}

/// Counts a chunk's symbols.
#[inline(always)]
fn count(chunk: &Chunk, counts: &mut Counts) {
    // Two tables, so that a repeated literal does not wait for its own last count.
    let mut syms = [[0u32; TOKEN_SYMS]; 2];
    let sym = |token: Token| token as usize & (TOKEN_SYMS - 1);
    let (pairs, last) = chunk.tokens[..chunk.len].as_chunks::<2>();
    for &[a, b] in pairs {
        syms[0][sym(a)] += 1;
        syms[1][sym(b)] += 1;
    }
    for &token in last {
        syms[0][sym(token)] += 1;
    }
    let [a, b] = &syms;
    counts.fill(0);
    for (lit, count) in counts[..NUM_LITERALS].iter_mut().enumerate() {
        *count = a[lit] + b[lit];
    }
    for sym in NUM_LITERALS..TOKEN_SYMS {
        let slot = length_slot(sym as u32 - TOKEN_LEN_BASE);
        counts[FIRST_LEN_SYM + slot] += a[sym] + b[sym];
    }
    counts[NUM_LITLEN_SYMS..].copy_from_slice(&chunk.slots);
    debug_assert_eq!(counts[END_OF_BLOCK], 0, "`finish_block` counts it");
}

/// About how many bits the symbols take with a code made for them, without the extra bits,
/// which any code needs.
#[inline(always)]
fn entropy(counts: &Counts) -> f32 {
    /// `n log2 n`, with the logarithm within 0.01.
    #[inline(always)]
    fn n_log_n(n: u32) -> f32 {
        // Counts are small; the conversion from `i32` is the one vectors have.
        let x = n as i32 as f32;
        let bits = x.to_bits();
        let exponent = (bits >> 23) as i32 as f32 - 127.0;
        let m = f32::from_bits(bits & 0x7f_ffff | 0x3f80_0000) - 1.0;
        x * (exponent + m + 0.344 * m * (1.0 - m))
    }
    #[inline(always)]
    fn code(counts: &[u32]) -> f32 {
        // Eight sums, so that the additions' order, and so the result, is the same
        // however this is compiled.
        let (mut total, mut sums) = (0, [0f32; 8]);
        for eight in counts.as_chunks::<8>().0 {
            for (sum, &n) in sums.iter_mut().zip(eight) {
                *sum += n_log_n(n);
                total += n;
            }
        }
        n_log_n(total) - sums.iter().sum::<f32>()
    }
    let (litlen, offset) = counts.split_at(NUM_LITLEN_SYMS);
    code(litlen) + code(offset)
}

#[cfg(target_arch = "x86_64")]
mod x86 {
    use std::arch::x86_64::*;

    use super::{
        COMPARED, HASH_MULTIPLIER, HASH_ORDER, LITERAL, MAX_OFFSET, PADDED, RUN, TABLE_LEN, Token,
    };

    /// How many bytes agree.
    #[target_feature(enable = "avx2,bmi1")]
    #[inline]
    pub(super) fn common_prefix(a: &[u8; COMPARED], b: &[u8; COMPARED]) -> usize {
        // SAFETY: each load reads its array's 32 bytes.
        let (a, b) = unsafe {
            (
                _mm256_loadu_si256(a.as_ptr().cast()),
                _mm256_loadu_si256(b.as_ptr().cast()),
            )
        };
        let equal = _mm256_movemask_epi8(_mm256_cmpeq_epi8(a, b)) as u32;
        (!equal).trailing_zeros() as usize
    }

    /// Writes the literals as tokens. The compiler does not vectorize the portable loop once
    /// it is inlined in the parser.
    #[target_feature(enable = "avx2")]
    #[inline]
    pub(super) fn write_literals(literals: &[u8; RUN], tokens: &mut [Token; RUN]) {
        let bytes = _mm_cvtsi64_si128(i64::from_le_bytes(*literals));
        let symbols = _mm256_cvtepu8_epi32(bytes);
        store(
            tokens,
            _mm256_or_si256(symbols, _mm256_set1_epi32(LITERAL as i32)),
        );
    }

    /// The positions a pass covers: few enough that its arrays stay in the L1 cache, and
    /// enough that the table pass's stores are done when vectors read them back.
    const PASS: usize = 512;

    #[inline(always)]
    fn load(words: &[u32; 8]) -> __m256i {
        // SAFETY: the array is 32 bytes; this is AVX, which the callers have.
        unsafe { _mm256_loadu_si256(words.as_ptr().cast()) }
    }

    #[inline(always)]
    fn store(words: &mut [u32; 8], v: __m256i) {
        // SAFETY: as in `load`.
        unsafe { _mm256_storeu_si256(words.as_mut_ptr().cast(), v) }
    }

    /// [`Fast::find`](super::Fast::find) but for the chunks' ends, eight positions at a time:
    /// the hashes and the comparisons are vectors, and only the table is not.
    #[target_feature(enable = "avx2")]
    #[inline]
    pub(super) fn find(
        input: &[u8; PADDED],
        table: &mut [u32; TABLE_LEN],
        offsets: &mut [u16; PADDED],
        hits: &mut [u8; PADDED / 8],
        len: usize,
    ) {
        // Each position's four bytes, from the eight bytes at positions 0 and 4.
        let words = _mm256_setr_epi8(
            0, 1, 2, 3, 1, 2, 3, 4, 2, 3, 4, 5, 3, 4, 5, 6, 0, 1, 2, 3, 1, 2, 3, 4, 2, 3, 4, 5, 3,
            4, 5, 6,
        );
        let multiplier = _mm256_set1_epi32(HASH_MULTIPLIER as i32);
        let mut positions = _mm256_setr_epi32(0, 1, 2, 3, 4, 5, 6, 7);
        let mut index = [[0u32; 8]; PASS / 8];
        let mut new = [[0u32; 8]; PASS / 8];
        let mut old = [[0u32; 8]; PASS / 8];
        for base in (0..len).step_by(PASS) {
            let groups = (len - base).div_ceil(8).min(PASS / 8);
            for (i, (index, new)) in index.iter_mut().zip(&mut new).enumerate().take(groups) {
                let at = |pos: usize| {
                    let bytes: &[u8; 8] = input[pos..].first_chunk().expect("padded");
                    _mm_cvtsi64_si128(i64::from_le_bytes(*bytes))
                };
                let pos = base + 8 * i;
                let bytes = _mm256_set_m128i(at(pos + 4), at(pos));
                let key = _mm256_mullo_epi32(_mm256_shuffle_epi8(bytes, words), multiplier);
                let tag = _mm256_slli_epi32::<16>(_mm256_srli_epi32::<TAG_SHIFT>(key));
                store(index, _mm256_srli_epi32::<INDEX_SHIFT>(key));
                store(new, _mm256_or_si256(tag, positions));
                positions = _mm256_add_epi32(positions, _mm256_set1_epi32(8));
            }
            for ((index, new), old) in index.iter().zip(&new).zip(&mut old).take(groups) {
                let mut swap = |i: usize| {
                    let entry = &mut table[index[i] as usize & (TABLE_LEN - 1)];
                    u64::from(std::mem::replace(entry, new[i]))
                };
                for (i, pair) in old.as_chunks_mut::<2>().0.iter_mut().enumerate() {
                    // One store for two entries: the CPU's rate of stores is this loop's
                    // limit.
                    let both = swap(2 * i) | swap(2 * i + 1) << 32;
                    // SAFETY: a pair of `u32` is 8 bytes; the store is unaligned.
                    unsafe { pair.as_mut_ptr().cast::<u64>().write_unaligned(both) };
                }
            }
            for (i, (new, old)) in new.iter().zip(&old).enumerate().take(groups) {
                let offset = _mm256_sub_epi32(load(new), load(old));
                let too_far = _mm256_cmpgt_epi32(offset, _mm256_set1_epi32(MAX_OFFSET as i32));
                let not_before = _mm256_cmpgt_epi32(_mm256_set1_epi32(1), offset);
                let bad = _mm256_or_si256(too_far, not_before);
                hits[base / 8 + i] = !_mm256_movemask_ps(_mm256_castsi256_ps(bad)) as u8;
                let low = _mm256_and_si256(offset, _mm256_set1_epi32(0xffff));
                let packed = _mm256_packus_epi32(low, _mm256_setzero_si256());
                let packed = _mm256_castsi256_si128(_mm256_permute4x64_epi64::<0b10_00>(packed));
                let out: &mut [u16; 8] = offsets[base + 8 * i..].first_chunk_mut().expect("padded");
                // SAFETY: the array is 16 bytes.
                unsafe { _mm_storeu_si128(out.as_mut_ptr().cast(), packed) };
            }
        }
    }

    const INDEX_SHIFT: i32 = 32 - HASH_ORDER as i32;
    const TAG_SHIFT: i32 = 16 - HASH_ORDER as i32;
}
