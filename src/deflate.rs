//! The DEFLATE compressor: libdeflate's design, ported. Each level picks a
//! match finder and a parser; the blocks they produce are ended by [`block`], which writes
//! each as whichever of a dynamic, static, or stored block is smallest.

mod bitstream;
mod block;
mod default_costs;
#[cfg(any(target_arch = "x86_64", feature = "fast-level1"))]
mod fast;
mod huffman;
mod matchfinder;
mod near_optimal;
mod parse;
mod split;
mod tables;
#[cfg(any(target_arch = "x86_64", feature = "fast-level1"))]
mod variants;

use crate::alloc::try_box;

use self::{
    bitstream::BitWriter,
    matchfinder::{DeepChains, HashChains, HashTable, SMALL_INPUT_MAX},
    near_optimal::{NearOptimal, NearOptimalParams},
    parse::{Ctx, SearchParams, Seqs, try_new_seqs},
    split::MIN_BLOCK_LENGTH,
};

/// How a level compresses.
enum Strategy {
    /// Level 0: stored blocks only.
    Stored,
    /// Level 1 on CPUs without AVX2.
    Fastest(HashTable),
    /// Level 1 on those with it: a parser for short inputs that look like variants, one for other
    /// short inputs, and the same as [`Self::Fastest`] for long ones.
    #[cfg(any(target_arch = "x86_64", feature = "fast-level1"))]
    FastShort(fast::Fast, HashTable),
    /// Levels 2 to 5: lazy, but taking no 3-byte matches, and so keeping no 3-byte hash table. On
    /// BAM and BCF, libdeflate's 3-byte matches (within 8 KiB, when the input's bytes are
    /// varied) cost more than they save; text gets a longer minimum anyway.
    Lazy4(HashChains),
    /// Levels 6 and 7.
    Lazy(DeepChains),
    /// Levels 8 and 9.
    Lazy2(DeepChains),

    /// Levels 10 to 12.
    NearOptimal(Box<NearOptimal>),
}

/// The search for matches in chunks, with its settings. Only on CPUs with AVX2: on others it is
/// slower than the ordinary parsers.
#[cfg(target_arch = "x86_64")]
struct Searched {
    fast: fast::Fast,
    params: SearchParams,
    effort: fast::searched::Effort,
    /// Only for inputs that look like long reads. Others get little from it at the lower levels,
    /// and the ordinary parsers are faster.
    long_reads_only: bool,
    /// Don't look for 3-byte matches, of the levels whose chains can.
    without_len3: bool,
}

#[cfg(target_arch = "x86_64")]
impl Searched {
    /// The settings of `level`, or `None` for a level without, or if the tables cannot be
    /// allocated.
    fn try_new(level: u8) -> Option<Option<Self>> {
        // How deep to search, and to look ahead; the length to stop at.
        let (max_search_depth, lookahead_depth, nice_match_length) = match level {
            2 => (6, 2, 32),
            3 => (12, 3, 48),
            4 => (4, 1, 32),
            5 => (12, 3, 48),
            6 => (35, 17, 65),
            7 => (100, 50, 130),
            8 => (300, 150, 258),
            9 => (600, 300, 258),
            _ => return Some(None),
        };
        Some(Some(Self {
            fast: fast::Fast::try_new()?,
            params: SearchParams {
                max_search_depth,
                nice_match_length,
                lookahead_depth,
            },
            effort: fast::searched::Effort {
                guess: level < 4,
                best_blocks: level > 6,
            },
            long_reads_only: level < 6,
            without_len3: level == 6,
        }))
    }

    fn takes(&mut self, data: &[u8]) -> bool {
        data.len() <= SMALL_INPUT_MAX
            && (!self.long_reads_only
                || !variants::look_like_variants(data) && self.fast.looks_like_long_reads(data))
    }
}

/// A compressor for one level, with its match finder and block state, reused across inputs.
pub(crate) struct Deflater {
    strategy: Strategy,
    params: SearchParams,
    /// Inputs this short are stored: compressing them would rarely pay. Higher levels try
    /// harder.
    max_passthrough_size: usize,
    ctx: Ctx,
    /// How levels 2 to 9 compress inputs of up to [`SMALL_INPUT_MAX`] bytes, or those of them
    /// that look like long reads, on CPUs with AVX2.
    #[cfg(target_arch = "x86_64")]
    searched: Option<Searched>,
    /// Room for a block's sequences, for the levels that keep them.
    seqs: Option<Box<Seqs>>,
}

impl Deflater {
    /// A compressor at `level`, 0 to 12, or `None` if its tables cannot be allocated.
    pub(crate) fn try_new(level: u8) -> Option<Self> {
        #[cfg(target_arch = "x86_64")]
        if fast::has_avx2() {
            if level == 1 {
                return Self::try_new_fast();
            }
            let mut deflater = Self::try_new_ordinary(level)?;
            deflater.searched = Searched::try_new(level)?;
            return Some(deflater);
        }
        Self::try_new_ordinary(level)
    }

    /// As [`Self::try_new`], but the same on every CPU: only with the ordinary parsers.
    pub(crate) fn try_new_ordinary(level: u8) -> Option<Self> {
        let near_optimal =
            |max_search_depth, nice_match_length, passes, min_improvement, max_static| {
                let params = NearOptimalParams {
                    max_search_depth,
                    nice_match_length,
                    max_optim_passes: passes,
                    min_improvement_to_continue: min_improvement,
                    min_bits_to_use_nonfinal_path: min_improvement,
                    max_len_to_optimize_static_block: max_static,
                };
                Some(Strategy::NearOptimal(try_box(NearOptimal::try_new(
                    params,
                )?)?))
            };
        let (strategy, max_search_depth, nice_match_length) = match level {
            0 => (Strategy::Stored, 0, 0),
            1 => (Strategy::Fastest(HashTable::try_new()?), 0, 32),
            2 => (Strategy::Lazy4(HashChains::try_new()?), 4, 30),
            3 => (Strategy::Lazy4(HashChains::try_new()?), 6, 30),
            4 => (Strategy::Lazy4(HashChains::try_new()?), 8, 48),
            5 => (Strategy::Lazy4(HashChains::try_new()?), 12, 48),
            6 => (Strategy::Lazy(DeepChains::try_new()?), 35, 65),
            7 => (Strategy::Lazy(DeepChains::try_new()?), 100, 130),
            8 => (Strategy::Lazy2(DeepChains::try_new()?), 300, 258),
            9 => (Strategy::Lazy2(DeepChains::try_new()?), 600, 258),
            10 => (near_optimal(35, 75, 2, 32, 0)?, 35, 75),
            11 => (near_optimal(100, 150, 4, 16, 1000)?, 100, 150),
            _ => (near_optimal(300, 258, 10, 1, 10_000)?, 300, 258),
        };
        let seqs = match strategy {
            Strategy::Stored | Strategy::NearOptimal(_) => None,
            _ => Some(try_new_seqs()?),
        };
        Some(Self {
            strategy,
            params: SearchParams {
                max_search_depth,
                nice_match_length,
                // libdeflate's look-ahead searches half as deep, but at levels 2 to 5 that
                // costs more than it saves.
                lookahead_depth: match level {
                    2 | 3 => 1,
                    4 => 2,
                    5 => 3,
                    _ => max_search_depth >> 1,
                },
            },
            max_passthrough_size: if level == 0 {
                usize::MAX
            } else {
                55 - 4 * usize::from(level.min(12))
            },
            ctx: Ctx::new(),
            #[cfg(target_arch = "x86_64")]
            searched: None,
            seqs,
        })
    }

    /// Level 1 with the fast parser, or `None` if its tables cannot be allocated.
    #[cfg(any(target_arch = "x86_64", feature = "fast-level1"))]
    pub(crate) fn try_new_fast() -> Option<Self> {
        let mut deflater = Self::try_new_ordinary(1)?;
        let Strategy::Fastest(table) = deflater.strategy else {
            unreachable!("level 1's strategy")
        };
        deflater.strategy = Strategy::FastShort(fast::Fast::try_new()?, table);
        Some(deflater)
    }

    /// Compresses `data` into `out` as raw DEFLATE, returning the length written, or `None`
    /// if it does not fit.
    pub(crate) fn compress(&mut self, data: &[u8], out: &mut [u8]) -> Option<usize> {
        if data.len() <= self.max_passthrough_size {
            return compress_stored(data, out);
        }
        let mut w = BitWriter::new(out);
        let (ctx, params) = (&mut self.ctx, self.params);
        #[cfg(target_arch = "x86_64")]
        if let Some(searched) = &mut self.searched
            && searched.takes(data)
        {
            let (fast, coder) = (&mut searched.fast, &mut ctx.coder);
            let (params, effort) = (searched.params, searched.effort);
            macro_rules! compress {
                ($chains:ident, $lazy2:literal, $find3:literal) => {
                    fast.compress_searched::<$lazy2, $find3, _>(
                        $chains, params, effort, coder, data, &mut w,
                    )
                };
            }
            match &mut self.strategy {
                Strategy::Lazy4(chains) => {
                    compress!(chains, false, false);
                }
                // At level 6, looking for 3-byte matches took 2% to 16% of the time. They make Illumina BAM
                // 0.7% and BCF 0.3% smaller, and nothing else measured by more than 0.1%.
                Strategy::Lazy(chains) if searched.without_len3 => {
                    compress!(chains, false, false);
                }
                Strategy::Lazy(chains) => compress!(chains, false, true),
                Strategy::Lazy2(chains) => compress!(chains, true, true),
                _ => unreachable!("levels 2 to 9"),
            }
            return w.finish();
        }
        let seqs = self.seqs.as_deref_mut();
        let seqs = || seqs.expect("the parsing levels keep sequences");
        match &mut self.strategy {
            Strategy::Stored => unreachable!("level 0 stores every input"),
            Strategy::Fastest(table) => {
                parse::compress_fastest(table, ctx, seqs(), params.nice_match_length, data, &mut w);
            }
            #[cfg(any(target_arch = "x86_64", feature = "fast-level1"))]
            Strategy::FastShort(fast, _) if data.len() <= SMALL_INPUT_MAX => {
                if variants::look_like_variants(data) {
                    fast.compress_quick(&mut ctx.coder, data, &mut w);
                } else {
                    fast.compress(&mut ctx.coder, data, &mut w);
                }
            }
            #[cfg(any(target_arch = "x86_64", feature = "fast-level1"))]
            Strategy::FastShort(_, table) => {
                parse::compress_fastest(table, ctx, seqs(), params.nice_match_length, data, &mut w);
            }
            // Inputs up to 64 KiB, BGZF's, keep positions without a window to move.
            Strategy::Lazy4(chains) if data.len() <= SMALL_INPUT_MAX => {
                parse::compress_lazy::<false, true, false, _>(
                    chains,
                    ctx,
                    seqs(),
                    params,
                    data,
                    &mut w,
                );
            }
            Strategy::Lazy4(chains) => {
                parse::compress_lazy::<false, false, false, _>(
                    chains,
                    ctx,
                    seqs(),
                    params,
                    data,
                    &mut w,
                );
            }
            Strategy::Lazy(chains) if data.len() <= SMALL_INPUT_MAX => {
                parse::compress_lazy::<false, true, true, _>(
                    chains,
                    ctx,
                    seqs(),
                    params,
                    data,
                    &mut w,
                );
            }
            Strategy::Lazy(chains) => {
                parse::compress_lazy::<false, false, true, _>(
                    chains,
                    ctx,
                    seqs(),
                    params,
                    data,
                    &mut w,
                );
            }
            Strategy::Lazy2(chains) if data.len() <= SMALL_INPUT_MAX => {
                parse::compress_lazy::<true, true, true, _>(
                    chains,
                    ctx,
                    seqs(),
                    params,
                    data,
                    &mut w,
                );
            }
            Strategy::Lazy2(chains) => {
                parse::compress_lazy::<true, false, true, _>(
                    chains,
                    ctx,
                    seqs(),
                    params,
                    data,
                    &mut w,
                );
            }
            Strategy::NearOptimal(n) => n.compress(ctx, data, &mut w),
        }
        w.finish()
    }
}

/// The most raw DEFLATE data `len` bytes can compress to: stored blocks, at worst, of which
/// there are at most one per [`MIN_BLOCK_LENGTH`] bytes, each with a 5-byte header.
pub(crate) fn compress_bound(len: usize) -> usize {
    5 * len.div_ceil(MIN_BLOCK_LENGTH).max(1) + len
}

/// Writes `data` as stored blocks of up to 65,535 bytes.
fn compress_stored(data: &[u8], out: &mut [u8]) -> Option<usize> {
    let mut w = BitWriter::new(out);
    if data.is_empty() {
        w.write_stored(true, data);
    }
    let mut pieces = data.chunks(usize::from(u16::MAX)).peekable();
    while let Some(piece) = pieces.next() {
        w.write_stored(pieces.peek().is_none(), piece);
        if w.overflowed() {
            return None;
        }
    }
    w.finish()
}
