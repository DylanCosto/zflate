//! A file of any size, from a reader to a writer: each thread reads a batch, works on it, and
//! leaves it to be written in its turn.
//!
//! No thread only reads or only writes, and a batch stays in the cache of the one that works on
//! it. A thread that is done before its turn to write leaves its batch to whichever thread
//! writes the one before, and goes on.

use std::{
    collections::VecDeque,
    io::{self, Read, Write},
    num::NonZero,
    sync::{Condvar, Mutex, MutexGuard, PoisonError},
    thread::{self, Scope},
};

use super::{
    BATCH, Block, EOF_MARKER, MAX_BLOCK_DATA, MAX_BLOCK_SIZE, compress_batch, decompress_batch,
    whole_blocks,
};
use crate::{CompressionLevel, Compressor, DecompressionError, Decompressor};

/// What [`decompress_stream`] found.
#[derive(Clone, Copy, Debug, Eq, PartialEq)]
#[must_use = "a file may be cut off without an error: see `has_eof_marker`"]
#[non_exhaustive]
pub struct Decompressed {
    /// The length of the data written.
    pub len: u64,
    /// Whether the file ends with the [`EOF_MARKER`]. If not, it may be cut off, though between
    /// two blocks.
    pub has_eof_marker: bool,
}

/// Decompresses a BGZF file of any size from `from` to `to`, on up to `threads` threads.
///
/// The caller's thread is one of them, and the others are started as there is work for them.
/// They read and write in turns, whichever is free, so that nothing waits for the reading or
/// the writing but what needs it. Each takes a few MB of memory. `from` and `to` need no
/// buffers of their own.
///
/// To use the data rather than to store it, implement [`Write`]: `to` gets it in order, up to
/// 512 KB at a time.
///
/// # Errors
///
/// - Any error of `from` or `to`.
/// - [`io::ErrorKind::InvalidData`] if the file is not BGZF or is damaged. It wraps a
///   [`DecompressionError`].
/// - [`io::ErrorKind::UnexpectedEof`] if the file is cut off inside a block.
///
/// The data from before the error has been written, but for up to 512 KB just before any damage.
/// An error of `to` is returned once a read that has begun is done.
///
/// # Panics
///
/// If the decompressors cannot be allocated, or if `from` or `to` panics.
pub fn decompress_stream(
    mut from: impl Read + Send,
    mut to: impl Write + Send,
    threads: NonZero<usize>,
) -> io::Result<Decompressed> {
    /// What a batch is taken from: at the usual ratios, about 6 full blocks. It must hold one of
    /// any size.
    const READ: usize = 160 << 10;
    /// The most data in a batch, so that it is not much larger than others if it compresses very
    /// well.
    const DATA: usize = 8 * MAX_BLOCK_SIZE;

    let mut len = 0;
    let mut has_eof_marker = false;
    // What was read after the last batch's blocks.
    let mut carry = Vec::new();
    // Why there is no more to read, if not for the end of the file.
    let mut failed = None;
    run(
        threads,
        |input: &mut Vec<u8>| {
            input.clear();
            // Room for what `read_to_end` tries to read past the end, too.
            input.reserve(READ + 64);
            input.append(&mut carry);
            if failed.is_none() {
                let more = (READ - input.len()) as u64;
                failed = from.by_ref().take(more).read_to_end(input).err();
            }
            // The blocks from before an error come first.
            let (_, used) = whole_blocks(input, DATA).map_err(invalid)?;
            if used == 0 {
                return match failed.take() {
                    Some(error) => Err(error),
                    None if input.is_empty() => Ok(false),
                    None => Err(io::ErrorKind::UnexpectedEof.into()),
                };
            }
            has_eof_marker = input[..used].ends_with(&EOF_MARKER);
            carry.extend_from_slice(&input[used..]);
            input.truncate(used);
            Ok(true)
        },
        Decompressor::new,
        |decompressor, input, output| {
            let (blocks, _) = whole_blocks(input, usize::MAX).map_err(invalid)?;
            output.resize(blocks.iter().map(Block::data_len).sum(), 0);
            let mut rest = &mut output[..];
            for blocks in blocks.chunks(BATCH) {
                let mut outs: [&mut [u8]; BATCH] = Default::default();
                for (out, block) in outs.iter_mut().zip(blocks) {
                    *out = rest.split_off_mut(..block.data_len).expect("the sum");
                }
                if !decompress_batch(decompressor, blocks, &mut outs[..blocks.len()]) {
                    return Err(invalid(DecompressionError::BadData));
                }
            }
            Ok(())
        },
        |output| {
            len += output.len() as u64;
            to.write_all(output)
        },
    )?;
    to.flush()?;
    Ok(Decompressed {
        len,
        has_eof_marker,
    })
}

fn invalid(error: DecompressionError) -> io::Error {
    io::Error::new(io::ErrorKind::InvalidData, error)
}

/// Compresses all of `from`, of any size, to a BGZF file in `to`, on up to `threads` threads.
///
/// The file is the one that [`compress`](super::compress) gives, [`EOF_MARKER`] included.
/// Returns its length. The threads, and `from` and `to`, are as for [`decompress_stream`].
///
/// # Errors
///
/// Any error of `from` or `to`. The blocks of the data before it have been written, but for up
/// to 256 KB just before it.
///
/// # Panics
///
/// If the compressors cannot be allocated, or if `from` or `to` panics.
pub fn compress_stream(
    mut from: impl Read + Send,
    mut to: impl Write + Send,
    level: CompressionLevel,
    threads: NonZero<usize>,
) -> io::Result<u64> {
    let mut len = EOF_MARKER.len() as u64;
    run(
        threads,
        |input: &mut Vec<u8>| {
            const READ: usize = BATCH * MAX_BLOCK_DATA;
            input.clear();
            input.reserve(READ + 64);
            Ok(from.by_ref().take(READ as u64).read_to_end(input)? > 0)
        },
        || Compressor::new(level),
        |compressor, input, output| {
            output.resize(BATCH * MAX_BLOCK_SIZE, 0);
            let len = compress_batch(compressor, input, output);
            output.truncate(len);
            Ok(())
        },
        |output| {
            len += output.len() as u64;
            to.write_all(output)
        },
    )?;
    to.write_all(&EOF_MARKER)?;
    to.flush()?;
    Ok(len)
}

/// How many batches may wait to be written, for each thread, before no more are read.
const WAITING: usize = 4;

/// Reads batches with `read`, which returns whether there was one, turns each into output with
/// `work`, and passes them to `write` in order, on up to `threads` threads.
fn run<S>(
    threads: NonZero<usize>,
    read: impl FnMut(&mut Vec<u8>) -> io::Result<bool> + Send,
    new: impl Fn() -> S + Sync,
    work: impl Fn(&mut S, &[u8], &mut Vec<u8>) -> io::Result<()> + Sync,
    write: impl FnMut(&[u8]) -> io::Result<()> + Send,
) -> io::Result<()> {
    let shared = Shared {
        input: Mutex::new(Input {
            read,
            batches: 0,
            threads: 1,
            ended: false,
        }),
        output: Mutex::new(Output {
            write: Some(write),
            next: 0,
            waiting: VecDeque::new(),
            spare: Vec::new(),
            error: None,
            stopped: false,
        }),
        room: Condvar::new(),
        threads: threads.get(),
        new,
        work,
    };
    thread::scope(|scope| shared.work(scope));
    match shared.output.into_inner().expect(POISONED).error {
        Some(error) => Err(error),
        None => Ok(()),
    }
}

/// What the threads share. Where both locks are held, the input's was taken first.
struct Shared<R, N, K, W> {
    input: Mutex<Input<R>>,
    output: Mutex<Output<W>>,
    /// Signalled when a batch has been written, and when `stopped` is set.
    room: Condvar,
    /// The most threads there may be.
    threads: usize,
    new: N,
    work: K,
}

struct Input<R> {
    read: R,
    /// How many batches have been read.
    batches: usize,
    /// How many threads there are, or were asked for.
    threads: usize,
    /// There is nothing more to read, or reading failed.
    ended: bool,
}

struct Output<W> {
    /// Taken by the thread that is writing.
    write: Option<W>,
    /// The number of the batch to write next, which is the first in `waiting`.
    next: usize,
    /// The batches that are done, and gaps for those that are not.
    waiting: VecDeque<Option<io::Result<Vec<u8>>>>,
    /// Buffers to use again.
    spare: Vec<Vec<u8>>,
    /// The first error in the file's order.
    error: Option<io::Error>,
    /// After an error, or a panic in any thread: nothing more is to be read or written.
    stopped: bool,
}

const POISONED: &str = "no thread panics with the output locked";

impl<S, R, N, K, W> Shared<R, N, K, W>
where
    R: FnMut(&mut Vec<u8>) -> io::Result<bool> + Send,
    N: Fn() -> S + Sync,
    K: Fn(&mut S, &[u8], &mut Vec<u8>) -> io::Result<()> + Sync,
    W: FnMut(&[u8]) -> io::Result<()> + Send,
{
    /// Works on batches until there are no more: what each thread does.
    fn work<'scope>(&'scope self, scope: &'scope Scope<'scope, '_>) {
        let _guard = StopOnPanic {
            shared: self,
            panicking: thread::panicking(),
        };
        let mut state = None;
        let mut data = Vec::new();
        while let Some((batch, read)) = self.read(scope, &mut data) {
            let result = read.and_then(|()| {
                let mut out = self.output().spare.pop().unwrap_or_default();
                (self.work)(state.get_or_insert_with(&self.new), &data, &mut out)?;
                Ok(out)
            });
            self.finish(batch, result);
        }
    }

    /// Reads the next batch into `data`, and returns its number, or `None` if there is no more
    /// to do. Starts another thread, if there may be one, for the batch after it.
    fn read<'scope>(
        &'scope self,
        scope: &'scope Scope<'scope, '_>,
        data: &mut Vec<u8>,
    ) -> Option<(usize, io::Result<()>)> {
        // A panic of the reader's poisons it.
        let mut input = self.input.lock().ok()?;
        if input.ended {
            return None;
        }
        let batch = input.batches;
        // This holds up only those who would wait for it too: writing does not need the input.
        let limit = self.threads.saturating_mul(WAITING);
        let output = self
            .room
            .wait_while(self.output(), |o| !o.stopped && batch - o.next >= limit)
            .expect(POISONED);
        if output.stopped {
            return None;
        }
        drop(output);

        let result = match (input.read)(data) {
            Ok(true) => Ok(()),
            Ok(false) => {
                input.ended = true;
                return None;
            }
            Err(error) => {
                input.ended = true;
                Err(error)
            }
        };
        input.batches += 1;
        if !input.ended && input.threads < self.threads {
            input.threads += 1;
            let started = thread::Builder::new().spawn_scoped(scope, || self.work(scope));
            if started.is_err() {
                // The system has no more to give: those there are do the work.
                input.threads = self.threads;
            }
        }
        Some((batch, result))
    }

    /// Leaves a batch's result to be written, and writes those whose turn it is, unless another
    /// thread is at it, which then writes this one too.
    fn finish(&self, batch: usize, result: io::Result<Vec<u8>>) {
        let mut output = self.output();
        let place = batch - output.next;
        if output.waiting.len() <= place {
            output.waiting.resize_with(place + 1, || None);
        }
        output.waiting[place] = Some(result);
        let Some(mut write) = output.write.take() else {
            return;
        };
        while !output.stopped
            && let Some(result) = output.waiting.front_mut().and_then(Option::take)
        {
            drop(output);
            let result = result.and_then(|data| write(&data).map(|()| data));
            output = self.output();
            match result {
                Ok(data) => output.spare.push(data),
                Err(error) => {
                    output.error = Some(error);
                    output.stopped = true;
                }
            }
            output.waiting.pop_front();
            output.next += 1;
            self.room.notify_all();
        }
        output.write = Some(write);
    }
}

impl<R, N, K, W> Shared<R, N, K, W> {
    fn output(&self) -> MutexGuard<'_, Output<W>> {
        self.output.lock().expect(POISONED)
    }
}

/// Stops the other threads if the one that has it panics: its batch never comes, and they must
/// not wait for it.
struct StopOnPanic<'a, R, N, K, W> {
    shared: &'a Shared<R, N, K, W>,
    /// Whether it was panicking already: the caller may be a destructor that saves a file.
    panicking: bool,
}

impl<R, N, K, W> Drop for StopOnPanic<'_, R, N, K, W> {
    fn drop(&mut self) {
        if thread::panicking() && !self.panicking {
            let output = self.shared.output.lock();
            output.unwrap_or_else(PoisonError::into_inner).stopped = true;
            self.shared.room.notify_all();
        }
    }
}
