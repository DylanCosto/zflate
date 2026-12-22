//! BGZF, the blocked gzip of BAM, BCF and bgzipped VCF files, on one thread or several.
//!
//! A BGZF file is a run of gzip members of at most 64 KiB, each of which records its own length,
//! so that they can be found, and then compressed or decompressed, independently.
//!
//! - [`compress`] and [`decompress`] take a whole file in memory.
//! - [`ParallelCompressor`] and [`ParallelDecompressor`] take one a part at a time, for files
//!   that do not fit in memory.
//! - [`compress_block`] and [`Block`] take one block, for callers with their own threads.
//!
//! The threads are the standard library's, started for each call and joined before it returns. A
//! call never uses more than it has work for, and the output does not depend on how many there
//! are.
//!
//! There are no readers, writers, indexes or virtual offsets here.
//!
//! # Examples
//!
//! ```
//! use std::thread::available_parallelism;
//! use zflate::{CompressionLevel, bgzf};
//!
//! # fn main() -> Result<(), Box<dyn std::error::Error>> {
//! let data = b"ACGTTGCA".repeat(100_000);
//! let threads = available_parallelism()?;
//! let file = bgzf::compress(&data, CompressionLevel::FASTEST, threads);
//! assert_eq!(bgzf::decompress(&file, threads)?, data);
//! # Ok(())
//! # }
//! ```
//!
//! Decompressing a file of any size, a part at a time:
//!
//! ```
//! use std::io::{self, Read, Write};
//! use std::num::NonZero;
//! use zflate::bgzf::ParallelDecompressor;
//!
//! fn decompress(mut from: impl Read, mut to: impl Write, threads: NonZero<usize>) -> io::Result<()> {
//!     const PART: u64 = 16 << 20;
//!     let mut decompressor = ParallelDecompressor::new(threads);
//!     let (mut input, mut output) = (Vec::new(), Vec::new());
//!     loop {
//!         let read = from.by_ref().take(PART).read_to_end(&mut input)?;
//!         if read == 0 {
//!             break;
//!         }
//!         let used = decompressor.decompress(&input, &mut output).map_err(io::Error::other)?;
//!         to.write_all(&output)?;
//!         // The start of a block whose end is not read yet.
//!         input.drain(..used);
//!     }
//!     if input.is_empty() { Ok(()) } else { Err(io::ErrorKind::UnexpectedEof.into()) }
//! }
//! # let data = vec![b'A'; 1_000_000];
//! # let one = NonZero::<usize>::MIN;
//! # let file = zflate::bgzf::compress(&data, zflate::CompressionLevel::FASTEST, one);
//! # let mut out = Vec::new();
//! # decompress(&file[..], &mut out, one).unwrap();
//! # assert_eq!(out, data);
//! # assert!(decompress(&file[..file.len() - 1], &mut out, one).is_err());
//! ```

#![forbid(unsafe_code)]

use std::{
    fmt,
    num::NonZero,
    sync::{
        Mutex,
        atomic::{AtomicBool, Ordering},
    },
    thread,
};

use crate::{
    CompressionError, CompressionLevel, Compressor, DecompressionError, Decompressor, crc32,
};

/// The most data that is certain to fit in one block, however little it compresses: 65,280
/// bytes, as in htslib and bgzip.
pub const MAX_BLOCK_DATA: usize = 0xff00;

/// The largest a block can be, compressed, and also the most data it can hold: 64 KiB.
pub const MAX_BLOCK_SIZE: usize = 1 << 16;

/// The empty block that ends a BGZF file, by which a reader can tell that it is all there.
pub const EOF_MARKER: [u8; 28] = [
    0x1f, 0x8b, 8, 4, 0, 0, 0, 0, 0, 0xff, 6, 0, b'B', b'C', 2, 0, 0x1b, 0, 3, 0, 0, 0, 0, 0, 0, 0,
    0, 0,
];

/// A block's gzip header, up to its extra field: the magic number, DEFLATE, and FEXTRA as the
/// only flag.
const MAGIC: [u8; 4] = [0x1f, 0x8b, 8, 4];
/// The gzip header with the extra field's length.
const FIXED_HEADER: usize = 12;
/// The whole header as written here: the extra field has only the block's size.
const HEADER: usize = 18;
/// The CRC32 and the length of the data.
const FOOTER: usize = 8;
/// The most bytes that DEFLATE can make of one: a match of 258 bytes takes at least 2 bits.
const MAX_EXPANSION: usize = 258 * 4;

/// How many blocks a thread takes at a time: enough that taking them costs nothing, and few
/// enough that the threads finish together.
const BATCH: usize = 8;

/// One BGZF block, found but not decompressed.
#[derive(Clone, Copy, Debug)]
pub struct Block<'a> {
    deflate: &'a [u8],
    crc32: u32,
    data_len: usize,
    size: usize,
}

impl<'a> Block<'a> {
    /// Finds the block at the start of `bytes`.
    ///
    /// Returns `None` if `bytes` ends before the block does, or is empty: with more of the file,
    /// there may be one. The next block starts [`size`](Self::size) bytes later.
    ///
    /// Only the header and the lengths are checked here; [`decompress`](Self::decompress) checks
    /// the rest.
    ///
    /// # Errors
    ///
    /// [`DecompressionError::BadData`] if `bytes` does not start with a BGZF block, however much
    /// follows. An ordinary gzip file is not one.
    pub fn split_from(bytes: &'a [u8]) -> Result<Option<Self>, DecompressionError> {
        use DecompressionError::BadData;
        let magic = &bytes[..bytes.len().min(MAGIC.len())];
        if !MAGIC.starts_with(magic) {
            return Err(BadData);
        }
        let Some(header) = bytes.first_chunk::<FIXED_HEADER>() else {
            return Ok(None);
        };
        let start = FIXED_HEADER + usize::from(u16::from_le_bytes([header[10], header[11]]));
        let Some(extra) = bytes.get(FIXED_HEADER..start) else {
            return Ok(None);
        };
        let size = block_size(extra).ok_or(BadData)?;
        let end = size
            .checked_sub(FOOTER)
            .filter(|&end| end >= start)
            .ok_or(BadData)?;
        let Some(block) = bytes.get(..size) else {
            return Ok(None);
        };
        let (deflate, footer) = block[start..].split_at(end - start);
        let word = |at: usize| {
            u32::from_le_bytes([footer[at], footer[at + 1], footer[at + 2], footer[at + 3]])
        };
        let data_len = word(4) as usize;
        // A length that the data cannot have: found here, before a buffer is made for it.
        if data_len > MAX_BLOCK_SIZE || data_len > deflate.len() * MAX_EXPANSION {
            return Err(BadData);
        }
        Ok(Some(Self {
            deflate,
            crc32: word(0),
            data_len,
            size,
        }))
    }

    /// The whole block's length in the file, header and footer included.
    pub fn size(&self) -> usize {
        self.size
    }

    /// The length of the data it holds, which is at most [`MAX_BLOCK_SIZE`]. It is 0 in the
    /// [`EOF_MARKER`].
    pub fn data_len(&self) -> usize {
        self.data_len
    }

    /// Decompresses the block into the start of `out`, checks its CRC32 and length, and returns
    /// [`data_len`](Self::data_len).
    ///
    /// # Errors
    ///
    /// [`DecompressionError::InsufficientSpace`] if `out` is shorter than
    /// [`data_len`](Self::data_len), and [`DecompressionError::BadData`] if the block is damaged.
    pub fn decompress(
        &self,
        decompressor: &mut Decompressor,
        out: &mut [u8],
    ) -> Result<usize, DecompressionError> {
        let out = out
            .get_mut(..self.data_len)
            .ok_or(DecompressionError::InsufficientSpace)?;
        let result = decompressor.deflate_decompress(self.deflate, out);
        if self.is_intact(result, out) {
            Ok(self.data_len)
        } else {
            Err(DecompressionError::BadData)
        }
    }

    /// Whether `result`, from decompressing the block into `out`, is what its footer says. Data
    /// that does not fit in `out`, which has the length in the footer, is damaged too.
    fn is_intact(&self, result: Result<usize, DecompressionError>, out: &[u8]) -> bool {
        result == Ok(self.data_len) && crc32(0, out) == self.crc32
    }
}

/// The size of a block, from the BC subfield of its gzip extra field.
fn block_size(mut extra: &[u8]) -> Option<usize> {
    loop {
        let (&[id1, id2, len1, len2], rest) = extra.split_first_chunk()?;
        let (value, rest) = rest.split_at_checked(usize::from(u16::from_le_bytes([len1, len2])))?;
        if let ([b'B', b'C'], &[size1, size2]) = ([id1, id2], value) {
            return Some(usize::from(u16::from_le_bytes([size1, size2])) + 1);
        }
        extra = rest;
    }
}

/// Compresses `data` into `out` as one BGZF block, and returns the block's length.
///
/// # Errors
///
/// [`CompressionError::InsufficientSpace`] if the block does not fit in `out`, or `data` in a
/// block. With at most [`MAX_BLOCK_DATA`] bytes of data and [`MAX_BLOCK_SIZE`] bytes of `out`,
/// both always fit.
pub fn compress_block(
    compressor: &mut Compressor,
    data: &[u8],
    out: &mut [u8],
) -> Result<usize, CompressionError> {
    use CompressionError::InsufficientSpace;
    let room = out.len().min(MAX_BLOCK_SIZE);
    if data.len() > MAX_BLOCK_SIZE || room < HEADER + FOOTER {
        return Err(InsufficientSpace);
    }
    let len = compressor.deflate_compress(data, &mut out[HEADER..room - FOOTER])?;
    let size = HEADER + len + FOOTER;
    // The end marker's header is every block's, but for the size at its end, less 1 so that
    // 64 KiB fits in 16 bits. The casts lose nothing: neither length is over 64 KiB.
    out[..HEADER].copy_from_slice(&EOF_MARKER[..HEADER]);
    out[HEADER - 2..HEADER].copy_from_slice(&((size - 1) as u16).to_le_bytes());
    let footer = &mut out[HEADER + len..size];
    footer[..4].copy_from_slice(&crc32(0, data).to_le_bytes());
    footer[4..].copy_from_slice(&(data.len() as u32).to_le_bytes());
    Ok(size)
}

/// Compresses `data` to a whole BGZF file on up to `threads` threads.
///
/// Its blocks hold [`MAX_BLOCK_DATA`] bytes each, but for the last, and the [`EOF_MARKER`]
/// follows them. To compress a file a part at a time, see [`ParallelCompressor`].
///
/// # Panics
///
/// If the compressors cannot be allocated.
pub fn compress(data: &[u8], level: CompressionLevel, threads: NonZero<usize>) -> Vec<u8> {
    let mut out = Vec::new();
    ParallelCompressor::new(level, threads).compress_into(data, &mut out, &EOF_MARKER);
    out
}

/// Decompresses a whole BGZF file, or any run of whole blocks, on up to `threads` threads.
///
/// To decompress a file a part at a time, see [`ParallelDecompressor`].
///
/// A file cut off between two blocks decompresses to what is left of it: whether `file` ends
/// with the [`EOF_MARKER`] tells, and is for the caller to check.
///
/// # Errors
///
/// [`DecompressionError::BadData`] if anything in `file` is not a BGZF block, or a block is
/// damaged or cut off.
///
/// # Panics
///
/// If the decompressors cannot be allocated.
pub fn decompress(file: &[u8], threads: NonZero<usize>) -> Result<Vec<u8>, DecompressionError> {
    let mut out = Vec::new();
    if ParallelDecompressor::new(threads).decompress(file, &mut out)? == file.len() {
        Ok(out)
    } else {
        Err(DecompressionError::BadData)
    }
}

/// Compresses a file to BGZF a part at a time, each on several threads.
///
/// It keeps a compressor for each thread, made when first needed, but not the threads: there are
/// none between calls. Parts of 16 MiB or more keep them busy.
pub struct ParallelCompressor {
    level: CompressionLevel,
    threads: NonZero<usize>,
    /// Each thread's compressor, and room for a batch of blocks.
    states: Vec<Option<(Compressor, Vec<u8>)>>,
}

impl ParallelCompressor {
    /// Creates one that uses up to `threads` threads, the caller's among them.
    pub fn new(level: CompressionLevel, threads: NonZero<usize>) -> Self {
        Self {
            level,
            threads,
            states: Vec::new(),
        }
    }

    /// Compresses `data`, the file's next part, to BGZF blocks, which replace what is in `out`.
    ///
    /// The [`EOF_MARKER`] is left to the caller, to write after the last part.
    ///
    /// The last block holds what is left of `data`. If each part but the last is a multiple of
    /// [`MAX_BLOCK_DATA`] bytes, the file is the same as [`compress`] gives.
    ///
    /// # Panics
    ///
    /// If the compressors cannot be allocated.
    pub fn compress(&mut self, data: &[u8], out: &mut Vec<u8>) {
        self.compress_into(data, out, &[]);
    }

    /// Replaces `out` with the blocks of `data` and then `end`.
    fn compress_into(&mut self, data: &[u8], out: &mut Vec<u8>, end: &[u8]) {
        let level = self.level;
        // Each batch goes to a buffer of its own, as where it belongs in `out` depends on the
        // size of those before it.
        let batch = batch_len(data.len().div_ceil(MAX_BLOCK_DATA), self.threads);
        let mut batches: Vec<(&[u8], Vec<u8>)> = data
            .chunks(batch * MAX_BLOCK_DATA)
            .map(|data| (data, Vec::new()))
            .collect();
        for_each(
            batches.iter_mut(),
            self.threads,
            &mut self.states,
            || (Compressor::new(level), vec![0; BATCH * MAX_BLOCK_SIZE]),
            |(compressor, room), (data, blocks)| {
                let mut len = 0;
                for data in data.chunks(MAX_BLOCK_DATA) {
                    len += compress_block(compressor, data, &mut room[len..])
                        .expect("0xff00 bytes fit in a block, and each block has 64 KiB");
                }
                // Only as long as they are, for memory that is written once and not cleared.
                *blocks = room[..len].to_vec();
            },
        );

        let len: usize = batches.iter().map(|(_, blocks)| blocks.len()).sum();
        set_len(out, len + end.len());
        let mut rest = &mut out[..];
        let mut copies = Vec::with_capacity(batches.len());
        for (_, blocks) in batches {
            let out = rest.split_off_mut(..blocks.len()).expect("the sum");
            copies.push((blocks, out));
        }
        rest.copy_from_slice(end);
        // By value, so that each buffer is freed once it is copied.
        for_each(
            copies.into_iter(),
            self.threads,
            &mut Vec::new(),
            || (),
            |(), (blocks, out)| out.copy_from_slice(&blocks),
        );
    }
}

impl fmt::Debug for ParallelCompressor {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.debug_struct("ParallelCompressor")
            .field("level", &self.level)
            .field("threads", &self.threads)
            .finish_non_exhaustive()
    }
}

/// Decompresses a BGZF file a part at a time, each on several threads.
///
/// It keeps a decompressor for each thread, made when first needed, but not the threads: there
/// are none between calls. Parts of 16 MiB or more keep them busy.
pub struct ParallelDecompressor {
    threads: NonZero<usize>,
    /// Each thread's.
    states: Vec<Option<Decompressor>>,
}

impl ParallelDecompressor {
    /// Creates one that uses up to `threads` threads, the caller's among them.
    pub fn new(threads: NonZero<usize>) -> Self {
        Self {
            threads,
            states: Vec::new(),
        }
    }

    /// Decompresses the whole blocks at the start of `bytes`, the file's next part.
    ///
    /// Their data replaces what is in `out`. Returns the length of the blocks: what follows it
    /// in `bytes` is the start of a block that ends in the file's next part, and has to be given
    /// again, with that part after it. At the end of the file, it means that the file is cut off.
    ///
    /// # Errors
    ///
    /// [`DecompressionError::BadData`] if anything in `bytes` is not a BGZF block, or a block is
    /// damaged. `out` then holds unspecified bytes.
    ///
    /// # Panics
    ///
    /// If the decompressors cannot be allocated.
    pub fn decompress(
        &mut self,
        bytes: &[u8],
        out: &mut Vec<u8>,
    ) -> Result<usize, DecompressionError> {
        let mut blocks = Vec::new();
        let (mut used, mut len) = (0, 0);
        while let Some(block) = Block::split_from(&bytes[used..])? {
            used += block.size;
            len += block.data_len;
            blocks.push(block);
        }

        set_len(out, len);
        let mut rest = &mut out[..];
        let mut outs = Vec::with_capacity(blocks.len());
        for block in &blocks {
            outs.push(rest.split_off_mut(..block.data_len).expect("the sum"));
        }
        let batch = batch_len(blocks.len(), self.threads);
        let failed = AtomicBool::new(false);
        for_each(
            blocks.chunks(batch).zip(outs.chunks_mut(batch)),
            self.threads,
            &mut self.states,
            Decompressor::new,
            |decompressor, (blocks, outs)| {
                if !failed.load(Ordering::Relaxed) && !decompress_batch(decompressor, blocks, outs)
                {
                    failed.store(true, Ordering::Relaxed);
                }
            },
        );
        if failed.into_inner() {
            return Err(DecompressionError::BadData);
        }
        Ok(used)
    }
}

impl fmt::Debug for ParallelDecompressor {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.debug_struct("ParallelDecompressor")
            .field("threads", &self.threads)
            .finish_non_exhaustive()
    }
}

/// Decompresses at most [`BATCH`] blocks, each into the same-numbered buffer, which has its data's
/// length. Returns whether they were all intact.
fn decompress_batch(
    decompressor: &mut Decompressor,
    blocks: &[Block<'_>],
    outs: &mut [&mut [u8]],
) -> bool {
    // Two at a time on 64-bit Arm.
    let mut deflate: [&[u8]; BATCH] = [&[]; BATCH];
    for (deflate, block) in deflate.iter_mut().zip(blocks) {
        *deflate = block.deflate;
    }
    let mut results = [Ok(0); BATCH];
    let results = &mut results[..blocks.len()];
    decompressor.deflate_decompress_batch(&deflate[..blocks.len()], outs, results);
    blocks
        .iter()
        .zip(results)
        .zip(outs)
        .all(|((block, result), out)| block.is_intact(*result, out))
}

/// How many of `blocks` blocks a thread takes at a time: fewer than [`BATCH`] if there are few
/// for `threads` threads, so that none waits long for the others at the end.
fn batch_len(blocks: usize, threads: NonZero<usize>) -> usize {
    (blocks / threads.get().saturating_mul(BATCH)).clamp(1, BATCH)
}

/// Makes `out` `len` bytes long, whatever they are, without clearing more than it must: that
/// would be one thread's work, and as slow as many threads' decompression.
fn set_len(out: &mut Vec<u8>, len: usize) {
    if out.capacity() < len {
        // Freed first, so that the two are not in memory together. The new one comes cleared
        // from the system, a page at a time as the threads write to it.
        *out = Vec::new();
        *out = vec![0; len];
    } else {
        out.resize(len, 0);
    }
}

/// Calls `work` on each item, on up to `threads` threads, this one among them. A thread that has
/// work makes its state with `new`, unless `states` has it from an earlier call.
fn for_each<T: Send, S: Send>(
    items: impl ExactSizeIterator<Item = T> + Send,
    threads: NonZero<usize>,
    states: &mut Vec<Option<S>>,
    new: impl Fn() -> S + Sync,
    work: impl Fn(&mut S, T) + Sync,
) {
    let threads = threads.get().min(items.len());
    if states.len() < threads {
        states.resize_with(threads, || None);
    }
    let Some((own, others)) = states[..threads].split_first_mut() else {
        return;
    };
    let items = Mutex::new(items);
    // The lock is held only in here, and not while an item is worked on.
    let next = || items.lock().expect("no panic with the lock held").next();
    let run = |state: &mut Option<S>| {
        while let Some(item) = next() {
            work(state.get_or_insert_with(&new), item);
        }
    };
    thread::scope(|scope| {
        for state in others {
            // If the system has no more threads to give, those there are do the work.
            let started = thread::Builder::new().spawn_scoped(scope, || run(state));
            if started.is_err() {
                break;
            }
        }
        run(own);
    });
}
