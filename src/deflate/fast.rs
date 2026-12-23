//! An experimental, faster level 1 for inputs up to [`SMALL_INPUT_MAX`] bytes, such as BGZF
//! blocks.
//!
//! The ordinary parsers decide one thing at a time, and on BAM data the CPU mispredicts most of
//! those decisions: whether a match starts here, how long the literal run is, how long the match
//! is. This one splits the work into passes that hardly branch:
//!
//! 1. [`find`](Fast::find): for every position, a recent one with the same seven bytes, and a
//!    bitmap of the positions that have one. Every position is looked up, but only half are
//!    inserted ([`is_inserted`]): on Alder Lake, which writes one cache line a cycle, the
//!    insertions were more than half of this pass. A match is then found at one of its first
//!    three bytes.
//! 2. [`better_literal`]: a guess at which chunks of the input are smaller with no matches at
//!    all, as most base qualities and many bases of long reads are. Those skip the next pass.
//! 3. [`parse`]: the greedy parse of the other chunks, from the bitmap. Each step takes up to
//!    16 literals and the match after them with no unpredictable branch. It is then one long
//!    chain of dependent loads, so [`LANES`] chunks are parsed at the same time, interleaved.
//!    Matches reach back across chunks but end with their own.
//! 4. The chunks' symbols are counted, and neighbouring chunks are joined into a block unless
//!    separate codes save enough ([`Fast::blocks`]).
//! 5. [`block`](super::block) builds nearly optimal codes, without a tree, and writes the
//!    tokens, eight at a time with AVX2, and the literal chunks from the input.
//!
//! ISA-L's igzip gave the ideas of one candidate a hash bucket, of tokens all alike for
//! literals and matches, and of converting them to bits with vectors; the passes, the lanes,
//! the literal chunks and the splitting are this module's.
//!
//! The portable and the AVX2 code give the same output.

mod blocks;
mod quick;
#[cfg(target_arch = "x86_64")]
pub(super) mod searched;

use crate::alloc::{Aligned, try_aligned_array, try_boxed_array};

use super::{
    bitstream::BitWriter,
    block::{BlockCoder, Body},
    matchfinder::{HASH_MULTIPLIER, SMALL_INPUT_MAX, WINDOW_SIZE, lz_extend},
    split::MIN_BLOCK_LENGTH,
    tables::{
        END_OF_BLOCK, FIRST_LEN_SYM, MAX_MATCH_LEN, MIN_MATCH_LEN, NUM_LITERALS, NUM_LITLEN_SYMS,
        NUM_OFFSET_SYMS,
    },
};

/// The unit of the parse, of the choice for literals alone, and of the block split.
pub(super) const CHUNK: usize = 2048;
const NUM_CHUNKS: usize = SMALL_INPUT_MAX.div_ceil(CHUNK);
/// How many chunks are parsed at the same time. More are no faster on Alder Lake.
const LANES: usize = 4;
/// Room past the input for loads that start in it.
const PADDING: usize = 64;
const PADDED: usize = SMALL_INPUT_MAX + 1 + PADDING;
/// The hash table's index bits. With 14, the output is 0.1% to 0.6% smaller, and the search
/// slower by enough to be no faster than ISA-L on one of the BAMs measured.
const HASH_ORDER: u32 = 13;
const TABLE_LEN: usize = 1 << HASH_ORDER;
/// Mix a position's fifth and sixth byte, and its seventh, into the hash of its first four.
/// Against six bytes, seven make long reads up to 0.5% smaller, and Illumina reads 0.5% to 0.7%
/// larger. Eight are 0.7% worse than seven on Nanopore reads with binned qualities, and at most
/// 0.2% better on others.
const HASH_MIX: [i16; 2] = [0x6b43, 0x3c6f];
/// The positions the search takes at a time.
#[cfg(target_arch = "x86_64")]
const PASS: usize = 256;
/// The bytes a step compares before it needs a loop.
const COMPARED: usize = 64;
/// The literals a step takes at most.
const RUN: usize = 16;
/// The shortest match taken. The search looks for seven bytes, but hashes can agree where bytes
/// do not.
const SHORTEST: usize = 4;
/// What a separate block must save over joining its neighbour, in bits, if either chunk where
/// they meet is all literals: a block's header, which the estimate leaves out, and the time to
/// build its codes. Lower is smaller and slower.
const SPLIT_COST: f32 = 700.0;
/// The same between two chunks with matches. There, splits save less for the time they take.
const MATCHED_SPLIT_COST: f32 = 2500.0;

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

/// How often each symbol occurs: the literal/length symbols, then the offset symbols.
type Counts = [u32; NUM_LITLEN_SYMS + NUM_OFFSET_SYMS];

/// A chunk of the input, parsed.
#[derive(Clone)]
pub(super) struct Chunk {
    /// At most one token a byte, and room for a step to write past them.
    tokens: [Token; CHUNK + RUN],
    len: usize,
    slots: [u32; NUM_OFFSET_SYMS],
    /// Whether the chunk is all literals. Its tokens, if it has any, are then not used.
    literal: bool,
    /// The bytes that it stands for: where they start, and how many. At level 1, always the
    /// whole chunk's; above, a chunk's last match may have some of the next one's.
    pub(super) begin: usize,
    pub(super) bytes: usize,
    /// Whether `searched` may still choose otherwise about `literal`.
    #[cfg(target_arch = "x86_64")]
    open: bool,
}

impl Chunk {
    /// The chunk's tokens, or `None` if it is all literals.
    pub(super) fn tokens(&self) -> Option<&[Token]> {
        (!self.literal).then(|| &self.tokens[..self.len])
    }
}

pub(super) struct Fast {
    /// The input, padded with zeros so that loads near its end stay in the buffer.
    input: Box<Aligned<u8, PADDED>>,
    /// The latest position with each hash, below 16 more bits of the hash.
    table: Box<Aligned<u32, TABLE_LEN>>,
    /// Each position's offset to its candidate, if its bit in `hits` is set.
    offsets: Box<Aligned<u16, PADDED>>,
    hits: Box<Aligned<u8, { PADDED / 8 }>>,
    chunks: Box<[Chunk; NUM_CHUNKS]>,
    counts: Box<[Counts; NUM_CHUNKS]>,
    /// The counts of the choice not taken, for the chunks that are open.
    #[cfg(target_arch = "x86_64")]
    others: Box<[Counts; NUM_CHUNKS]>,
}

impl Fast {
    pub(super) fn try_new() -> Option<Self> {
        Some(Self {
            input: try_aligned_array(0)?,
            table: try_aligned_array(0)?,
            offsets: try_aligned_array(0)?,
            hits: try_aligned_array(0)?,
            chunks: try_boxed_array(Chunk {
                tokens: [0; CHUNK + RUN],
                len: 0,
                slots: [0; NUM_OFFSET_SYMS],
                literal: false,
                begin: 0,
                bytes: 0,
                #[cfg(target_arch = "x86_64")]
                open: false,
            })?,
            counts: try_boxed_array([0; NUM_LITLEN_SYMS + NUM_OFFSET_SYMS])?,
            #[cfg(target_arch = "x86_64")]
            others: try_boxed_array([0; NUM_LITLEN_SYMS + NUM_OFFSET_SYMS])?,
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
    #[target_feature(enable = "avx2,bmi1,bmi2,lzcnt,popcnt")]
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
        self.find::<AVX2>(data);
        self.mark_literals::<AVX2>(len);
        let chunks = &mut self.chunks[..len.div_ceil(CHUNK)];
        parse::<AVX2>(&self.input, &self.offsets, &self.hits, chunks, len);
        for (i, (chunk, counts)) in chunks.iter().zip(self.counts.iter_mut()).enumerate() {
            match chunk.tokens() {
                Some(tokens) => count_tokens(tokens, &chunk.slots, counts),
                None => {
                    let literals: Option<&[u8; CHUNK]> = self.input[i * CHUNK..].first_chunk();
                    count_literals(literals.expect("a whole chunk"), counts);
                }
            }
        }
        self.blocks(coder, data, w);
    }

    /// Marks the chunks of the `len` bytes that [`find`](Self::find) has been over that look better
    /// as literals.
    #[inline(always)]
    fn mark_literals<const AVX2: bool>(&mut self, len: usize) {
        for (i, chunk) in self.chunks[..len.div_ceil(CHUNK)].iter_mut().enumerate() {
            let start = i * CHUNK;
            (chunk.begin, chunk.bytes) = (start, CHUNK.min(len - start));
            chunk.literal = start + CHUNK <= len
                && better_literal::<AVX2>(
                    self.input[start..].first_chunk().expect("a whole chunk"),
                    self.offsets[start..].first_chunk().expect("padded"),
                    self.hits[start / 8..].first_chunk().expect("a whole chunk"),
                );
        }
    }

    /// Copies the input, and finds each position's candidate: the latest inserted position
    /// before it with the same hash and tag, if it is in the window. That is almost always one with
    /// the same seven bytes; the parser checks.
    #[inline(always)]
    fn find<const AVX2: bool>(&mut self, data: &[u8]) {
        let len = data.len();
        // An empty entry reads as position 0 with tag 0, which the parser checks as any other.
        self.table.fill(0);
        // No load that starts in the input goes further.
        self.input[len..][..PADDING].fill(0);
        #[cfg(target_arch = "x86_64")]
        if AVX2 {
            // SAFETY: the caller's: the CPU has AVX2.
            unsafe {
                x86::find(
                    data,
                    &mut self.input,
                    &mut self.table,
                    &mut self.offsets,
                    &mut self.hits,
                );
            }
        }
        if !AVX2 {
            self.input[..len].copy_from_slice(data);
            for base in (0..len).step_by(8) {
                let mut hits = 0;
                for i in 0..8 {
                    let pos = base + i;
                    let word: &[u8; 8] = self.input[pos..].first_chunk().expect("padded");
                    let word = u64::from_le_bytes(*word);
                    // Signed products, as the vector instruction makes.
                    let mix = i32::from((word >> 32) as i16) * i32::from(HASH_MIX[0])
                        + i32::from((word >> 48) as u8) * i32::from(HASH_MIX[1]);
                    let key = (word as u32 ^ mix as u32).wrapping_mul(HASH_MULTIPLIER);
                    let entry = &mut self.table[(key >> (32 - HASH_ORDER)) as usize];
                    let new = key >> (16 - HASH_ORDER) << 16 | pos as u32;
                    // The offset, if the tags are equal. If not, more than any offset: the
                    // position in the table is lower, so nothing is borrowed from the tags.
                    let offset = new.wrapping_sub(*entry);
                    if is_inserted(pos) {
                        *entry = new;
                    }
                    let hit = offset.wrapping_sub(1) < MAX_OFFSET;
                    self.offsets[pos] = if hit { offset as u16 } else { 0 };
                    hits |= u8::from(hit) << i;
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
    /// than [`SPLIT_COST`] or [`MATCHED_SPLIT_COST`], and writes the blocks.
    #[inline(always)]
    fn blocks(&mut self, coder: &mut BlockCoder, data: &[u8], w: &mut BitWriter<'_>) {
        let num_chunks = data.len().div_ceil(CHUNK);
        // `compress_bound` allows one stored block's header for this many bytes.
        let mut more_blocks = data.len().div_ceil(MIN_BLOCK_LENGTH) - 1;
        let mut start = 0;
        let mut counts = self.counts[0];
        for next in 1..=num_chunks {
            let is_last = next == num_chunks;
            if !is_last {
                let literal = self.chunks[next - 1].literal || self.chunks[next].literal;
                let cost = if literal {
                    SPLIT_COST
                } else {
                    MATCHED_SPLIT_COST
                };
                let split = more_blocks > 0 && divergence(&counts, &self.counts[next]) > cost;
                if !split {
                    for (sum, &n) in counts.iter_mut().zip(&self.counts[next]) {
                        *sum += n;
                    }
                    continue;
                }
                more_blocks -= 1;
            }
            let (litlen, offset) = counts.split_at(NUM_LITLEN_SYMS);
            coder.freqs.litlen.copy_from_slice(litlen);
            coder.freqs.offset.copy_from_slice(offset);
            let end = (next * CHUNK).min(data.len());
            let block = &data[start * CHUNK..end];
            let body = Body::Chunks(&self.chunks[start..next]);
            coder.finish_block_quick(w, block, body, is_last);
            if is_last || w.overflowed() {
                return;
            }
            start = next;
            counts = self.counts[next];
        }
    }
}

/// Whether a position goes into the hash table: the odd ones of eight, then the even ones of the
/// next eight. With odd ones only, text that repeats every four bytes, as a VCF's genotypes do,
/// has lines whose changes are all at even positions and never found: one VCF doubled in size.
fn is_inserted(pos: usize) -> bool {
    (pos ^ pos >> 3) & 1 == 1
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
        && is_x86_feature_detected!("popcnt")
}

/// Whether a chunk is likely smaller as literals alone: if it has few long matches, and few
/// matches at all or few different bytes. The limits are fitted for speed and size to three
/// BAMs, from short, PacBio and Nanopore reads.
#[inline(always)]
fn better_literal<const AVX2: bool>(
    input: &[u8; CHUNK],
    offsets: &[u16; CHUNK + 64],
    hits: &[u8; CHUNK / 8],
) -> bool {
    // Half of the positions are in the hash table, so along a match about half have the match's
    // offset, mostly two apart. In every fourth 64 bytes, count the positions with the same
    // offset as the second after them, and those of them that follow another: the second count
    // is of matches of 11 bytes or so and longer, by their lengths.
    let (mut repeats, mut long) = (0, 0);
    for (i, hits) in hits.as_chunks::<8>().0.iter().enumerate().step_by(4) {
        let offsets = offsets[64 * i..].first_chunk().expect("64 more");
        let same = same_offsets::<AVX2>(offsets) & u64::from_le_bytes(*hits);
        repeats += same.count_ones();
        long += (same & same << 2).count_ones();
    }
    if repeats <= 4 {
        return true;
    }
    if repeats > 25 && long > 42 {
        return false;
    }
    // Count the pairs of equal bytes in a sample of 128, of 8,128 pairs.
    let mut counts = [0u8; 256];
    let mut pairs = 0;
    for piece in input.as_chunks::<256>().0 {
        for &byte in &piece[..16] {
            let count = &mut counts[usize::from(byte)];
            pairs += u32::from(*count);
            *count += 1;
        }
    }
    pairs >= if repeats <= 25 { 1450 } else { 1950 }
}

/// A bit for each of 64 positions, set if the second one after it has the same offset.
#[inline(always)]
fn same_offsets<const AVX2: bool>(offsets: &[u16; 66]) -> u64 {
    #[cfg(target_arch = "x86_64")]
    if AVX2 {
        // SAFETY: the caller's: the CPU has AVX2.
        return unsafe { x86::same_offsets(offsets) };
    }
    (0..64).fold(0, |bits, i| {
        bits | u64::from(offsets[i] == offsets[i + 2]) << i
    })
}

/// A chunk being parsed.
struct Lane<'a> {
    pos: usize,
    end: usize,
    /// Tokens so far.
    len: usize,
    chunk: &'a mut Chunk,
}

/// Parses the chunks of the `len` bytes of `input` that are not all literals, [`LANES`] at a
/// time.
#[inline(always)]
fn parse<const AVX2: bool>(
    input: &[u8; PADDED],
    offsets: &[u16; PADDED],
    hits: &[u8; PADDED / 8],
    chunks: &mut [Chunk],
    len: usize,
) {
    let step = |lane: &mut Lane<'_>| step::<AVX2>(input, offsets, hits, lane);
    let chunks = chunks.iter_mut().enumerate();
    let mut waiting = chunks
        .filter(|(_, chunk)| !chunk.literal)
        .map(|(i, chunk)| {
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
fn step<const AVX2: bool>(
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
    let run = run.min(end - start);

    // Without a hit, everything below works on offset 0, and its results are masked away.
    let pos = start + run;
    let offset = usize::from(offsets[pos & MASK]) & hit.wrapping_neg();
    let len = common_prefix::<AVX2>(input, pos & MASK, pos.wrapping_sub(offset) & MASK);
    let mut len = (len & hit.wrapping_neg()).min(end - pos);
    let miss = 1 - hit;
    let (slot, extra) = slot_and_extra(offset + miss);
    let mut token = (len as u32).wrapping_add(TOKEN_LEN_BASE)
        | slot << TOKEN_SLOT_SHIFT
        | extra << TOKEN_EXTRA_SHIFT;
    lane.chunk.slots[(slot & 31) as usize] += hit as u32;
    // Without a hit, `len` is 0, and this is false.
    if (len + SHORTEST * miss).wrapping_sub(SHORTEST) >= COMPARED - SHORTEST {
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
    lane.pos = pos + len;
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

/// Counts a parsed chunk's symbols.
#[inline(always)]
fn count_tokens(tokens: &[Token], slots: &[u32; NUM_OFFSET_SYMS], counts: &mut Counts) {
    // Two tables, so that a repeated literal does not wait for its own last count.
    let [mut a, mut b] = [[0u16; TOKEN_SYMS]; 2];
    let sym = |token: Token| token as usize & (TOKEN_SYMS - 1);
    let (pairs, last) = tokens.as_chunks::<2>();
    for &[x, y] in pairs {
        a[sym(x)] += 1;
        b[sym(y)] += 1;
    }
    for &x in last {
        a[sym(x)] += 1;
    }
    for (a, &b) in a.iter_mut().zip(&b) {
        *a += b;
    }
    counts.fill(0);
    let (literals, lens) = a.split_at(NUM_LITERALS);
    for (count, &n) in counts.iter_mut().zip(literals) {
        *count = u32::from(n);
    }
    // The lengths from 3 on: a slot each for the first eight, then four slots each of 2, 4, 8,
    // 16 and 32 lengths. The longest, 258, has a slot of its own.
    let by_slot = &mut counts[FIRST_LEN_SYM..];
    for (count, &n) in by_slot.iter_mut().zip(&lens[..8]) {
        *count = u32::from(n);
    }
    let sum = |lens: &[u16]| lens.iter().map(|&n| u32::from(n)).sum::<u32>();
    macro_rules! four_slots {
        ($($first:literal: $width:literal),+) => {$(
            let slots = lens[4 * $width..].as_chunks::<$width>().0;
            for (count, lens) in by_slot[$first..$first + 4].iter_mut().zip(slots) {
                *count = sum(lens);
            }
        )+};
    }
    four_slots!(8: 2, 12: 4, 16: 8, 20: 16, 24: 32);
    let longest = u32::from(lens[(MAX_MATCH_LEN - MIN_MATCH_LEN) as usize]);
    by_slot[27] -= longest;
    by_slot[28] = longest;
    counts[NUM_LITLEN_SYMS..].copy_from_slice(slots);
    debug_assert_eq!(counts[END_OF_BLOCK], 0, "`finish_block_quick` counts it");
}

/// Counts the bytes of a chunk of literals, fewer than 65,536.
#[inline(always)]
fn count_literals(literals: &[u8], counts: &mut Counts) {
    // Four tables, so that a repeated byte does not wait for its own last count.
    let [mut a, mut b, mut c, mut d] = [[0u16; 256]; 4];
    let (eights, rest) = literals.as_chunks::<8>();
    for eight in eights {
        let x = u64::from_le_bytes(*eight);
        let byte = |i: usize| usize::from((x >> (8 * i)) as u8);
        for i in [0, 4] {
            a[byte(i)] += 1;
            b[byte(i + 1)] += 1;
            c[byte(i + 2)] += 1;
            d[byte(i + 3)] += 1;
        }
    }
    for &byte in rest {
        a[usize::from(byte)] += 1;
    }
    counts.fill(0);
    for (i, count) in counts[..NUM_LITERALS].iter_mut().enumerate() {
        *count = u32::from(a[i] + b[i] + c[i] + d[i]);
    }
}

/// About how many bits two blocks save with a literal/length code each over one for both,
/// from how far their symbols' shares are from the shares of both blocks together: chi
/// squared, the first term of the entropies' difference, which needs no logarithm.
#[inline(always)]
fn divergence(a: &Counts, b: &Counts) -> f32 {
    let (a, b) = (&a[..NUM_LITLEN_SYMS], &b[..NUM_LITLEN_SYMS]);
    // Counts are small; the conversion from `i32` is the one vectors have.
    let total = |counts: &[u32]| counts.iter().sum::<u32>() as i32 as f32;
    let (total_a, total_b) = (total(a), total(b));
    // Sixteen sums, so that the additions' order, and so the result, is the same however this
    // is compiled.
    let mut sums = [0f32; 16];
    for (a, b) in a.as_chunks::<16>().0.iter().zip(b.as_chunks::<16>().0) {
        for ((sum, &a), &b) in sums.iter_mut().zip(a).zip(b) {
            let (a, b) = (a as i32 as f32, b as i32 as f32);
            let difference = a * total_b - b * total_a;
            *sum += difference * difference / (a + b).max(1.0);
        }
    }
    // Half of log2 e turns chi squared to bits.
    sums.iter().sum::<f32>() / (total_a * total_b) * 0.7213
}

#[cfg(target_arch = "x86_64")]
mod x86 {
    use std::arch::x86_64::*;

    use super::{
        Aligned, COMPARED, HASH_MIX, HASH_MULTIPLIER, HASH_ORDER, LITERAL, PADDED, PASS, RUN,
        TABLE_LEN, Token,
    };

    /// [`super::common_prefix`]'s comparison.
    #[target_feature(enable = "avx2,bmi1")]
    #[inline]
    pub(super) fn common_prefix(a: &[u8; COMPARED], b: &[u8; COMPARED]) -> usize {
        let equal = |i: usize| {
            u64::from(equal_bytes(
                &a.as_chunks::<32>().0[i],
                &b.as_chunks::<32>().0[i],
            ))
        };
        (!(equal(0) | equal(1) << 32)).trailing_zeros() as usize
    }

    /// A bit for each byte, set where `a` and `b` agree.
    #[target_feature(enable = "avx2")]
    #[inline]
    pub(super) fn equal_bytes(a: &[u8; 32], b: &[u8; 32]) -> u32 {
        // SAFETY: each load reads its array's 32 bytes.
        let equal = unsafe {
            _mm256_cmpeq_epi8(
                _mm256_loadu_si256(a.as_ptr().cast()),
                _mm256_loadu_si256(b.as_ptr().cast()),
            )
        };
        _mm256_movemask_epi8(equal) as u32
    }

    /// Writes the literals as tokens. The compiler does not vectorize the portable loop once
    /// it is inlined in the parser.
    #[target_feature(enable = "avx2")]
    #[inline]
    pub(super) fn write_literals(literals: &[u8; RUN], tokens: &mut [Token; RUN]) {
        let literals = literals.as_chunks::<8>().0;
        for (tokens, literals) in tokens.as_chunks_mut::<8>().0.iter_mut().zip(literals) {
            let bytes = _mm_cvtsi64_si128(i64::from_le_bytes(*literals));
            let symbols = _mm256_cvtepu8_epi32(bytes);
            store(
                tokens,
                _mm256_or_si256(symbols, _mm256_set1_epi32(LITERAL as i32)),
            );
        }
    }

    /// [`super::same_offsets`], 32 positions at a time.
    #[target_feature(enable = "avx2")]
    #[inline]
    pub(super) fn same_offsets(offsets: &[u16; 66]) -> u64 {
        let equal = |i: usize| {
            let load = |i: usize| {
                let offsets: &[u16; 16] = offsets[i..].first_chunk().expect("in the array");
                // SAFETY: the array is 32 bytes; this is AVX, which the caller has.
                unsafe { _mm256_loadu_si256(offsets.as_ptr().cast()) }
            };
            _mm256_cmpeq_epi16(load(i), load(i + 2))
        };
        let half = |i: usize| {
            let bytes = _mm256_packs_epi16(equal(i), equal(i + 16));
            // The pack takes 8 positions from each half by turns.
            let bytes = _mm256_permute4x64_epi64::<0b11_01_10_00>(bytes);
            u64::from(_mm256_movemask_epi8(bytes) as u32)
        };
        half(0) | half(32) << 32
    }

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
    /// the hashes and the comparisons are vectors, and only the table is not. Past the input's
    /// end, up to the end of the pass, it finds matches of the padding, which nothing uses.
    #[target_feature(enable = "avx2")]
    #[inline]
    pub(super) fn find(
        data: &[u8],
        input: &mut [u8; PADDED],
        table: &mut [u32; TABLE_LEN],
        offsets: &mut [u16; PADDED],
        hits: &mut [u8; PADDED / 8],
    ) {
        /// The bytes past a pass that its last positions need, and more, as whole cache lines.
        const AHEAD: usize = 64;
        const _: () = assert!(PADDED >= (super::SMALL_INPUT_MAX + 1) + AHEAD);

        // The first four bytes at each of eight positions, and the three after them.
        let first = _mm256_setr_epi8(
            0, 1, 2, 3, 1, 2, 3, 4, 2, 3, 4, 5, 3, 4, 5, 6, 4, 5, 6, 7, 5, 6, 7, 8, 6, 7, 8, 9, 7,
            8, 9, 10,
        );
        let next = _mm256_setr_epi8(
            4, 5, 6, -1, 5, 6, 7, -1, 6, 7, 8, -1, 7, 8, 9, -1, 8, 9, 10, -1, 9, 10, 11, -1, 10,
            11, 12, -1, 11, 12, 13, -1,
        );
        let [mix_low, mix_high] = HASH_MIX.map(|n| i32::from(n as u16));
        let hash_mix = _mm256_set1_epi32(mix_low | mix_high << 16);
        let mut positions = _mm256_setr_epi32(0, 1, 2, 3, 4, 5, 6, 7);
        let mut index = Aligned([[0u32; 8]; PASS / 8]);
        let mut new = Aligned([[0u32; 8]; PASS / 8]);

        // The input is copied a little ahead of its use, a pass at a time: if it is not in the
        // nearer caches, the wait for it overlaps with the work.
        let len = data.len();
        let start = len.min(AHEAD);
        input[..start].copy_from_slice(&data[..start]);
        for base in (0..len).step_by(PASS) {
            let from = base + AHEAD;
            if let Some(piece) = data.get(from..from + PASS) {
                input[from..from + PASS].copy_from_slice(piece);
            } else if from < len {
                input[from..len].copy_from_slice(&data[from..]);
            }

            let bytes: &[u8; PASS + AHEAD] = input[base..].first_chunk().expect("padded");
            for (i, (index, new)) in index.iter_mut().zip(new.iter_mut()).enumerate() {
                let bytes: &[u8; 16] = bytes[8 * i..].first_chunk().expect("a pass and more");
                // SAFETY: the array is 16 bytes.
                let bytes = unsafe { _mm_loadu_si128(bytes.as_ptr().cast()) };
                let bytes = _mm256_broadcastsi128_si256(bytes);
                let mix = _mm256_shuffle_epi8(bytes, next);
                let mix = _mm256_madd_epi16(mix, hash_mix);
                let word = _mm256_xor_si256(_mm256_shuffle_epi8(bytes, first), mix);
                let key = _mm256_mullo_epi32(word, _mm256_set1_epi32(HASH_MULTIPLIER as i32));
                store(index, _mm256_srli_epi32::<{ 32 - HASH_ORDER as i32 }>(key));
                // The tag above the position.
                let tag = _mm256_slli_epi32::<{ HASH_ORDER as i32 }>(key);
                store(new, _mm256_blend_epi16::<0b0101_0101>(tag, positions));
                positions = _mm256_add_epi32(positions, _mm256_set1_epi32(8));
            }

            let hits: &mut [u8; PASS / 8] = hits[base / 8..].first_chunk_mut().expect("padded");
            let offsets: &mut [u16; PASS] = offsets[base..].first_chunk_mut().expect("padded");
            let hits = hits.as_chunks_mut::<2>().0.iter_mut();
            let offsets = offsets.as_chunks_mut::<16>().0.iter_mut();
            let (index, new) = (index.as_chunks::<2>().0, new.as_chunks::<2>().0);
            for (((hits, offsets), index), new) in hits.zip(offsets).zip(index).zip(new) {
                let a = offsets_of::<1>(table, &index[0], &new[0]);
                let b = offsets_of::<0>(table, &index[1], &new[1]);
                // Packing makes a negative number 0, and one over 65,535 that, or -1 as a
                // signed one: what is positive then is an offset from 1 to 32,767.
                let packed = _mm256_packus_epi32(a, b);
                let packed = _mm256_permute4x64_epi64::<0b11_01_10_00>(packed);
                let hit = _mm256_cmpgt_epi16(packed, _mm256_setzero_si256());
                let hit = _mm256_permute4x64_epi64::<0b00_00_10_00>(_mm256_packs_epi16(hit, hit));
                *hits = (_mm256_movemask_epi8(hit) as u16).to_le_bytes();
                // SAFETY: the array is 32 bytes.
                unsafe { _mm256_storeu_si256(offsets.as_mut_ptr().cast(), packed) };
            }
        }
    }

    /// Looks up eight positions, given as their indices and new entries in the table, and
    /// returns how far each is from the entry it finds, tags included. Inserts the positions
    /// that are `ODD` modulo 2, each after its own look-up.
    #[target_feature(enable = "avx2")]
    #[inline]
    fn offsets_of<const ODD: usize>(
        table: &mut [u32; TABLE_LEN],
        index: &[u32; 8],
        new: &[u32; 8],
    ) -> __m256i {
        let mut old = _mm256_setzero_si256();
        macro_rules! look_up {
            ($($i:literal)+) => {$(
                // SAFETY: an index is 13 bits, below `TABLE_LEN`.
                let entry = unsafe { table.get_unchecked_mut(index[$i] as usize) };
                old = _mm256_blend_epi32::<{ 1 << $i }>(old, _mm256_set1_epi32(*entry as i32));
                if $i % 2 == ODD {
                    *entry = new[$i];
                }
            )+};
        }
        look_up!(0 1 2 3 4 5 6 7);
        _mm256_sub_epi32(load(new), old)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Calls `random(below)` for numbers under `below`.
    pub(super) fn random() -> impl FnMut(usize) -> usize {
        let mut x = 0x9e37_79b9_7f4a_7c15u64;
        move |below| {
            x ^= x << 13;
            x ^= x >> 7;
            x ^= x << 17;
            (x >> 20) as usize % below
        }
    }

    /// Copies from near and far, between runs, some of them long, of few or many different bytes.
    pub(super) fn copies_and_runs(random: &mut impl FnMut(usize) -> usize, runs: usize) -> Vec<u8> {
        let len = 1 + random(SMALL_INPUT_MAX);
        let mut data = Vec::with_capacity(len + 5000);
        while data.len() < len {
            let symbols = [2, 4, 20, 256][random(4)];
            for _ in 0..random(runs) {
                data.push(random(symbols) as u8);
            }
            if !data.is_empty() {
                let farthest = data.len().min([9, 40_000][random(2)]);
                let offset = 1 + random(farthest);
                for _ in 0..random(400) {
                    data.push(data[data.len() - offset]);
                }
            }
        }
        data.truncate(len);
        data
    }

    /// The passes find the same blocks with AVX2 and without.
    #[cfg(target_arch = "x86_64")]
    #[test]
    fn portable_code_agrees() {
        if !has_avx2() {
            return;
        }
        let mut random = random();
        let mut fast = Fast::try_new().expect("memory");
        let mut portable = Fast::try_new().expect("memory");
        for round in 0..200 {
            let data = copies_and_runs(&mut random, [30, 5000][round % 2]);
            let mut outs = [(); 2].map(|()| vec![0; crate::deflate_compress_bound(data.len())]);
            let [a, b] = &mut outs;
            let (mut a, mut b) = (BitWriter::new(a), BitWriter::new(b));
            fast.compress(&mut BlockCoder::new(), &data, &mut a);
            portable.compress_with::<false>(&mut BlockCoder::new(), &data, &mut b);
            let lens = [a, b].map(|w| w.finish().expect("room"));
            assert_eq!(lens[0], lens[1], "round {round}");
            assert!(outs[0] == outs[1], "round {round}");
        }
    }
}
