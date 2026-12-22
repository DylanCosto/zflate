//! BGZF: round trips on any number of threads, in memory and from a reader to a writer, blocks
//! that libdeflate reads as gzip, damaged and cut-off files, which must be told apart, and
//! readers and writers that are slow, fail or panic.

use std::{
    collections::HashSet,
    io::{self, Read, Write},
    num::NonZero,
    panic::{AssertUnwindSafe, catch_unwind},
    sync::{
        Mutex,
        atomic::{AtomicUsize, Ordering},
    },
    thread::{ThreadId, current},
    time::Duration,
};

use zflate::{
    CompressionError, CompressionLevel, Compressor, DecompressionError, Decompressor,
    bgzf::{
        Block, Decompressed, EOF_MARKER, MAX_BLOCK_DATA, MAX_BLOCK_SIZE, compress, compress_block,
        compress_stream, decompress, decompress_stream,
    },
};

const BAD: DecompressionError = DecompressionError::BadData;

fn threads(n: usize) -> NonZero<usize> {
    NonZero::new(n).expect("not 0")
}

/// A small deterministic xorshift generator, so failures reproduce.
struct Rng(u64);

impl Rng {
    fn next(&mut self) -> u64 {
        self.0 ^= self.0 << 13;
        self.0 ^= self.0 >> 7;
        self.0 ^= self.0 << 17;
        self.0
    }

    fn below(&mut self, n: usize) -> usize {
        (self.next() % n as u64) as usize
    }

    /// Bytes that do not compress.
    fn noise(&mut self, n: usize) -> Vec<u8> {
        (0..n).map(|_| (self.next() >> 32) as u8).collect()
    }

    /// Bases, which compress to about a quarter.
    fn bases(&mut self, n: usize) -> Vec<u8> {
        (0..n).map(|_| b"ACGT"[self.below(4)]).collect()
    }
}

const LEVEL_1: CompressionLevel = CompressionLevel::FASTEST;

/// A file decompressed as a stream: what came out, and what was returned.
fn stream(file: &[u8], n: usize) -> (Vec<u8>, io::Result<Decompressed>) {
    let mut out = Vec::new();
    let result = decompress_stream(file, &mut out, threads(n));
    (out, result)
}

/// The file's blocks, which must be all of it.
fn blocks(mut file: &[u8]) -> Vec<(Block<'_>, &[u8])> {
    let mut out = Vec::new();
    while let Some(block) = Block::split_from(file).expect("a block") {
        let (bytes, rest) = file.split_at(block.size());
        out.push((block, bytes));
        file = rest;
    }
    assert_eq!(file, b"", "after the last block");
    out
}

/// The file as libdeflate decompresses its blocks, as ordinary gzip members.
fn libdeflate(file: &[u8]) -> Result<Vec<u8>, libdeflater::DecompressionError> {
    let mut decompressor = libdeflater::Decompressor::new();
    let mut out = Vec::new();
    for (block, bytes) in blocks(file) {
        let start = out.len();
        out.resize(start + block.data_len(), 0);
        let len = decompressor.gzip_decompress(bytes, &mut out[start..])?;
        assert_eq!(len, block.data_len());
    }
    Ok(out)
}

#[test]
fn round_trips_do_not_depend_on_threads() {
    let mut rng = Rng(1);
    let batch = 4 * MAX_BLOCK_DATA;
    for len in [
        0,
        1,
        MAX_BLOCK_DATA - 1,
        MAX_BLOCK_DATA,
        MAX_BLOCK_DATA + 1,
        batch,
        batch + 1,
        2_000_000,
    ] {
        for data in [rng.noise(len), rng.bases(len), vec![b'A'; len]] {
            for level in [0, 1, 6] {
                let level = CompressionLevel::new(level).expect("a level");
                let file = compress(&data, level, threads(1));
                assert!(file.ends_with(&EOF_MARKER));
                assert!(libdeflate(&file).as_ref() == Ok(&data), "{len} bytes");
                let found = blocks(&file);
                assert_eq!(found.len(), len.div_ceil(MAX_BLOCK_DATA) + 1);
                for n in [1, 2, 5, 64] {
                    assert!(compress(&data, level, threads(n)) == file, "{n} threads");
                    let out = decompress(&file, threads(n));
                    assert!(out.as_ref() == Ok(&data), "{len} bytes, {n} threads");

                    let mut streamed = Vec::new();
                    let size = compress_stream(&data[..], &mut streamed, level, threads(n));
                    assert_eq!(size.expect("no error"), file.len() as u64);
                    assert!(streamed == file, "{len} bytes, {n} threads, a stream");
                    let (out, found) = stream(&file, n);
                    assert!(out == data, "{len} bytes, {n} threads, a stream");
                    let found = found.expect("no error");
                    assert_eq!((found.len, found.has_eof_marker), (len as u64, true));
                }
            }
        }
    }
}

#[test]
fn any_number_of_threads_will_do() {
    let data = Rng(7).bases(300_000);
    let file = compress(&data, LEVEL_1, threads(1));
    let max = NonZero::<usize>::MAX;
    assert!(compress(&data, LEVEL_1, max) == file);
    assert!(stream(&file, usize::MAX).0 == data);
    assert!(decompress(&file, max) == Ok(data));
}

#[test]
fn every_level_fits_a_block() {
    let mut rng = Rng(2);
    let mut decompressor = Decompressor::new();
    let mut out = vec![0; MAX_BLOCK_SIZE];
    let mut check = vec![0; MAX_BLOCK_SIZE];
    for data in [
        rng.noise(MAX_BLOCK_DATA),
        rng.bases(MAX_BLOCK_DATA),
        Vec::new(),
    ] {
        for level in 0..=12 {
            let level = CompressionLevel::new(level).expect("a level");
            let mut compressor = Compressor::new(level);
            let size = compress_block(&mut compressor, &data, &mut out).expect("fits");
            let block = Block::split_from(&out).expect("a block").expect("whole");
            assert_eq!((block.size(), block.data_len()), (size, data.len()));
            assert_eq!(
                block.decompress(&mut decompressor, &mut check),
                Ok(data.len())
            );
            assert!(check[..data.len()] == data, "{level:?}");
            // In exactly its size, and in one byte less.
            let mut exact = vec![0; size];
            let result = compress_block(&mut compressor, &data, &mut exact);
            assert!(result == Ok(size) || result == Err(CompressionError::InsufficientSpace));
            let short = &mut out[..size - 1];
            assert_eq!(
                compress_block(&mut compressor, &data, short),
                Err(CompressionError::InsufficientSpace)
            );
        }
    }
}

#[test]
fn a_block_holds_64_kib_if_it_compresses() {
    let mut compressor = Compressor::new(LEVEL_1);
    // More room than a block can use.
    let mut out = vec![0; 2 * MAX_BLOCK_SIZE];
    let full = vec![b'A'; MAX_BLOCK_SIZE];
    let size = compress_block(&mut compressor, &full, &mut out).expect("fits");
    assert!(decompress(&out[..size], threads(1)) == Ok(full));

    let noise = Rng(3).noise(MAX_BLOCK_SIZE);
    let too_long = vec![b'A'; MAX_BLOCK_SIZE + 1];
    for data in [&noise, &too_long] {
        assert_eq!(
            compress_block(&mut compressor, data, &mut out),
            Err(CompressionError::InsufficientSpace)
        );
    }
    for room in 0..26 {
        assert_eq!(
            compress_block(&mut compressor, b"", &mut out[..room]),
            Err(CompressionError::InsufficientSpace)
        );
    }
}

#[test]
fn a_cut_off_file_is_not_a_damaged_one() {
    let data = Rng(5).bases(100_000);
    let file = compress(&data, LEVEL_1, threads(1));
    let mut ends = vec![0];
    for (block, _) in blocks(&file) {
        ends.push(ends[ends.len() - 1] + block.size());
    }
    // Every length near a block's start or end, and some between.
    for len in (0..file.len())
        .filter(|len| len % 997 == 0 || ends.iter().any(|end| len.abs_diff(*end) < 40))
    {
        let whole = ends.contains(&len);
        let out = decompress(&file[..len], threads(2));
        assert_eq!(out.is_ok(), whole, "{len}");
        let (streamed, found) = stream(&file[..len], 2);
        assert!(data.starts_with(&streamed), "{len}");
        match found {
            Ok(found) => {
                assert!(whole && !found.has_eof_marker, "{len}");
                assert!(out == Ok(streamed), "{len}");
            }
            Err(error) => {
                assert!(!whole, "{len}");
                assert_eq!(error.kind(), io::ErrorKind::UnexpectedEof, "{len}");
            }
        }
        // One block alone.
        let first = Block::split_from(&file[..len]).expect("no damage");
        assert_eq!(first.is_some(), len >= ends[1], "{len}");
    }
}

/// The part of `out` that must have been written before an error at `at` in the data.
fn is_what_came_before(out: &[u8], data: &[u8], at: usize) -> bool {
    data.starts_with(out) && out.len() <= at && at - out.len() <= 8 * MAX_BLOCK_SIZE
}

#[test]
fn a_stream_stops_at_damage() {
    let data = Rng(8).bases(6_000_000);
    let file = compress(&data, LEVEL_1, threads(4));
    let (mut at, mut start) = (0, 0);
    for (i, (block, bytes)) in blocks(&file).into_iter().enumerate() {
        // In the data, found by the CRC32 or the decoder; and in the header, found when reading.
        for (offset, step) in [(bytes.len() / 2, 9), (0, 7)] {
            if i % step == 0 {
                let bad = changed(&file, |f| f[at + offset] ^= 1);
                for n in [1, 5] {
                    let (out, found) = stream(&bad, n);
                    let error = found.expect_err("damage");
                    assert_eq!(error.kind(), io::ErrorKind::InvalidData);
                    let inner = error.get_ref().and_then(|e| e.downcast_ref());
                    assert_eq!(inner, Some(&BAD));
                    assert!(is_what_came_before(&out, &data, start), "block {i}");
                }
            }
        }
        at += block.size();
        start += block.data_len();
    }
}

/// Reads a few bytes at a time, with interruptions, and then `end`.
struct Drip<'a> {
    data: &'a [u8],
    calls: usize,
    end: fn() -> io::Result<usize>,
}

impl Read for Drip<'_> {
    fn read(&mut self, out: &mut [u8]) -> io::Result<usize> {
        self.calls += 1;
        if self.calls.is_multiple_of(5) {
            return Err(io::ErrorKind::Interrupted.into());
        }
        if self.data.is_empty() {
            return (self.end)();
        }
        let n = out.len().min(self.calls * 37 % 3001);
        self.data.read(&mut out[..n.max(1)])
    }
}

/// Takes `room` bytes, a few at a time, and then does `full`.
struct Small {
    data: Vec<u8>,
    room: usize,
    full: fn() -> io::Result<usize>,
}

impl Write for Small {
    fn write(&mut self, data: &[u8]) -> io::Result<usize> {
        let n = data.len().min(self.room - self.data.len()).min(5003);
        if n == 0 {
            return (self.full)();
        }
        self.data.extend_from_slice(&data[..n]);
        Ok(n)
    }

    fn flush(&mut self) -> io::Result<()> {
        Ok(())
    }
}

#[test]
fn readers_and_writers_may_be_slow_and_may_fail() {
    let data = Rng(9).bases(3_000_000);
    let file = compress(&data, LEVEL_1, threads(4));
    let broken = || Err(io::ErrorKind::ConnectionReset.into());
    let drip = |data, end| Drip {
        data,
        calls: 0,
        end,
    };
    for n in [1, 2, 6] {
        let n = threads(n);
        let mut out = Vec::new();
        let found = decompress_stream(drip(&file, || Ok(0)), &mut out, n).expect("no error");
        assert!(out == data && found.has_eof_marker);
        out.clear();
        compress_stream(drip(&data, || Ok(0)), &mut out, LEVEL_1, n).expect("no error");
        assert!(out == file);

        // Fails when all has been read but the end of the file.
        out.clear();
        let error = decompress_stream(drip(&file, broken), &mut out, n).expect_err("fails");
        assert_eq!(error.kind(), io::ErrorKind::ConnectionReset);
        assert!(is_what_came_before(&out, &data, data.len()));
        out.clear();
        let error = compress_stream(drip(&data, broken), &mut out, LEVEL_1, n).expect_err("fails");
        assert_eq!(error.kind(), io::ErrorKind::ConnectionReset);
        assert!(file.starts_with(&out) && out.len() > file.len() / 2);

        for room in [0, 1_000_000, data.len() - 1] {
            let mut to = Small {
                data: Vec::new(),
                room,
                full: || Err(io::ErrorKind::StorageFull.into()),
            };
            let error = decompress_stream(&file[..], &mut to, n).expect_err("fails");
            assert_eq!(error.kind(), io::ErrorKind::StorageFull);
            assert!(to.data == data[..room]);
        }
        // Room for all but the end marker, which is written last.
        let mut to = Small {
            data: Vec::new(),
            room: file.len() - 1,
            full: || Ok(0),
        };
        let error = compress_stream(&data[..], &mut to, LEVEL_1, n).expect_err("fails");
        assert_eq!(error.kind(), io::ErrorKind::WriteZero);
    }
}

/// The blocks that were read before a failure are not lost with it, however much data they hold,
/// and nothing is read after it.
#[test]
fn what_was_read_before_a_failure_is_written() {
    struct FailsOnce<'a>(&'a [u8], bool);
    impl Read for FailsOnce<'_> {
        fn read(&mut self, out: &mut [u8]) -> io::Result<usize> {
            assert!(!self.1, "read again after an error");
            if self.0.is_empty() {
                self.1 = true;
                return Err(io::ErrorKind::ConnectionReset.into());
            }
            self.0.read(out)
        }
    }
    for data in [vec![0; 40_000_000], Rng(11).bases(2_000_000)] {
        let file = compress(&data, CompressionLevel::DEFAULT, threads(4));
        for n in [1, 4] {
            let mut out = Vec::new();
            let result = decompress_stream(FailsOnce(&file, false), &mut out, threads(n));
            let error = result.expect_err("fails");
            assert_eq!(error.kind(), io::ErrorKind::ConnectionReset);
            assert!(out == data, "{} of {} bytes", out.len(), data.len());
        }
    }
}

/// A file with a block for each record, as some writers make, is not read a few bytes at a time.
#[test]
fn small_blocks_are_taken_many_at_a_time() {
    struct Calls<'a>(&'a [u8], &'a AtomicUsize);
    impl Read for Calls<'_> {
        fn read(&mut self, out: &mut [u8]) -> io::Result<usize> {
            self.1.fetch_add(1, Ordering::Relaxed);
            self.0.read(out)
        }
    }
    let data = Rng(12).bases(1_000_000);
    let mut compressor = Compressor::new(LEVEL_1);
    let mut block = vec![0; MAX_BLOCK_SIZE];
    let mut file = Vec::new();
    for record in data.chunks(100) {
        let size = compress_block(&mut compressor, record, &mut block).expect("fits");
        file.extend_from_slice(&block[..size]);
        file.extend_from_slice(&EOF_MARKER);
    }
    let calls = AtomicUsize::new(0);
    let mut out = Vec::new();
    let found = decompress_stream(Calls(&file, &calls), &mut out, threads(4)).expect("no error");
    assert!(out == data && found.has_eof_marker);
    let calls = calls.into_inner();
    assert!(calls < 50, "{calls} calls for {} bytes", file.len());
}

/// More than one thread is used, but not more than were given, and `to` is flushed.
#[test]
fn the_threads_given_are_used() {
    struct Shared<'a>(&'a [u8], &'a Mutex<HashSet<ThreadId>>);
    impl Read for Shared<'_> {
        fn read(&mut self, out: &mut [u8]) -> io::Result<usize> {
            std::thread::sleep(Duration::from_micros(500));
            self.1.lock().expect("no panic").insert(current().id());
            self.0.read(out)
        }
    }
    struct Flushed(bool);
    impl Write for Flushed {
        fn write(&mut self, data: &[u8]) -> io::Result<usize> {
            self.0 = false;
            Ok(data.len())
        }
        fn flush(&mut self) -> io::Result<()> {
            self.0 = true;
            Ok(())
        }
    }
    let data = Rng(13).bases(10_000_000);
    for n in [1, 3] {
        let ids = Mutex::new(HashSet::new());
        let mut to = Flushed(false);
        compress_stream(Shared(&data, &ids), &mut to, LEVEL_1, threads(n)).expect("no error");
        let used = ids.into_inner().expect("no panic").len();
        assert!(used <= n && (used > 1) == (n > 1), "{used} threads of {n}");
        assert!(to.0, "not flushed");
    }
}

/// A destructor may save a file while its thread panics: that panic is not the stream's.
#[test]
fn a_stream_works_while_its_thread_panics() {
    struct Save<'a>(&'a [u8], &'a mut Vec<u8>);
    impl Drop for Save<'_> {
        fn drop(&mut self) {
            compress_stream(
                self.0,
                &mut *self.1,
                CompressionLevel::new(6).expect("a level"),
                threads(8),
            )
            .expect("no error");
        }
    }
    let data = Rng(14).bases(1_000_000);
    let file = compress(
        &data,
        CompressionLevel::new(6).expect("a level"),
        threads(4),
    );
    for round in 0..20 {
        let mut saved = Vec::new();
        let call = AssertUnwindSafe(|| {
            let _save = Save(&data, &mut saved);
            panic!("the caller's");
        });
        assert!(catch_unwind(call).is_err());
        assert!(saved == file, "round {round}: {} bytes", saved.len());
    }
}

/// A panic must wake the thread that waits for room to read more.
#[test]
fn a_panic_of_a_slow_writer_is_passed_on() {
    struct Late;
    impl Write for Late {
        fn write(&mut self, _: &[u8]) -> io::Result<usize> {
            std::thread::sleep(Duration::from_millis(300));
            panic!("the writer's");
        }
        fn flush(&mut self) -> io::Result<()> {
            Ok(())
        }
    }
    let data = vec![0; 40_000_000];
    let call =
        AssertUnwindSafe(|| compress_stream(&data[..], Late, CompressionLevel::NONE, threads(3)));
    assert!(catch_unwind(call).is_err());
}

/// A panic comes out of the call, rather than leaving the other threads waiting.
#[test]
fn a_panic_is_passed_on() {
    let data = Rng(10).bases(6_000_000);
    let file = compress(&data, LEVEL_1, threads(4));
    for n in [1, 2, 6] {
        for room in [0, 2_000_000] {
            let to = Small {
                data: Vec::new(),
                room,
                full: || panic!("the writer's"),
            };
            let call = AssertUnwindSafe(|| decompress_stream(&file[..], to, threads(n)));
            assert!(catch_unwind(call).is_err());

            let from = Drip {
                data: &file[..room / 2],
                calls: 0,
                end: || panic!("the reader's"),
            };
            let call = AssertUnwindSafe(|| decompress_stream(from, io::sink(), threads(n)));
            assert!(catch_unwind(call).is_err());
        }
    }
}

/// What is read but not written is in memory, so there must not be much of it.
#[test]
fn a_slow_writer_holds_up_the_reader() {
    struct Counted<'a>(&'a [u8], &'a AtomicUsize);
    impl Read for Counted<'_> {
        fn read(&mut self, out: &mut [u8]) -> io::Result<usize> {
            let n = self.0.read(out)?;
            self.1.fetch_add(n, Ordering::SeqCst);
            Ok(n)
        }
    }
    struct Slow<'a> {
        read: &'a AtomicUsize,
        written: usize,
        most: usize,
    }
    impl Write for Slow<'_> {
        fn write(&mut self, data: &[u8]) -> io::Result<usize> {
            std::thread::sleep(Duration::from_millis(1));
            let ahead = self
                .read
                .load(Ordering::SeqCst)
                .saturating_sub(self.written);
            self.most = self.most.max(ahead);
            self.written += data.len();
            Ok(data.len())
        }
        fn flush(&mut self) -> io::Result<()> {
            Ok(())
        }
    }
    // Stored, so that as much is written as is read.
    let data = vec![0; 40_000_000];
    let read = AtomicUsize::new(0);
    let mut to = Slow {
        read: &read,
        written: 0,
        most: 0,
    };
    let from = Counted(&data, &read);
    compress_stream(from, &mut to, CompressionLevel::NONE, threads(4)).expect("no error");
    // 4 batches for each thread, and a little for the blocks' headers.
    assert!(to.most <= 17 * 4 * MAX_BLOCK_DATA, "{} bytes", to.most);
}

/// `block` with `change` made to it.
fn changed(block: &[u8], change: impl FnOnce(&mut Vec<u8>)) -> Vec<u8> {
    let mut block = block.to_vec();
    change(&mut block);
    block
}

#[test]
fn what_is_not_bgzf_is_refused() {
    let mut out = vec![0; MAX_BLOCK_SIZE];
    let mut compressor = Compressor::new(LEVEL_1);
    let gzip = compressor.gzip_compress(b"ACGT", &mut out).expect("fits");
    // An ordinary gzip file, and a BAM that is not compressed.
    assert_eq!(Block::split_from(&out[..gzip]).unwrap_err(), BAD);
    assert_eq!(Block::split_from(b"BAM\x01").unwrap_err(), BAD);
    assert_eq!(Block::split_from(b"\x1f\x8c").unwrap_err(), BAD);

    let size = compress_block(&mut compressor, b"ACGT", &mut out).expect("fits");
    let good = &out[..size];
    let refused = |what: &str, change: fn(&mut Vec<u8>)| {
        assert_eq!(
            Block::split_from(&changed(good, change)).unwrap_err(),
            BAD,
            "{what}"
        );
    };
    refused("another flag", |b| b[3] |= 8);
    refused("no BC subfield", |b| b[12] = b'X');
    refused("a BC subfield of another length", |b| b[14] = 1);
    refused("a subfield past the extra field", |b| b[14] = 3);
    refused("an empty extra field", |b| b[10] = 0);
    refused("a size inside the header", |b| b[16..18].fill(0));
    refused("a size without room for the footer", |b| b[16] = 18 + 7 - 1);
    refused("a length over 64 KiB", |b| {
        let at = b.len() - 4;
        b[at..].copy_from_slice(&65_537_u32.to_le_bytes());
    });
    // The largest length a block may have, but more than so few bytes can decompress to.
    refused("a length out of proportion", |b| {
        let at = b.len() - 4;
        b[at..].copy_from_slice(&65_536_u32.to_le_bytes());
    });
}

#[test]
fn other_extra_subfields_are_skipped() {
    let mut out = vec![0; MAX_BLOCK_SIZE];
    let mut compressor = Compressor::new(LEVEL_1);
    let size = compress_block(&mut compressor, b"ACGT", &mut out).expect("fits");
    for (at, subfield) in [
        (12, &b"XY\x03\x00abc"[..]),
        (12, b"XY\x00\x00"),
        (18, b"BC\x02\x00\xff\xff"),
    ] {
        let block = changed(&out[..size], |b| {
            b.splice(at..at, subfield.iter().copied());
            b[10] += subfield.len() as u8;
            let bc = if at == 12 { 16 + subfield.len() } else { 16 };
            b[bc] += subfield.len() as u8;
        });
        assert_eq!(decompress(&block, threads(1)).as_deref(), Ok(&b"ACGT"[..]));
    }
}

#[test]
fn a_short_buffer_is_not_damage() {
    let file = compress(b"ACGT", LEVEL_1, threads(1));
    let block = Block::split_from(&file).expect("a block").expect("whole");
    let mut decompressor = Decompressor::new();
    assert_eq!(
        block.decompress(&mut decompressor, &mut [0; 3]),
        Err(DecompressionError::InsufficientSpace)
    );
    let mut out = [0; 6];
    assert_eq!(block.decompress(&mut decompressor, &mut out), Ok(4));
    assert_eq!(&out, b"ACGT\0\0");
}

/// A change to any byte that matters is found, whichever block and thread it is in, and never
/// panics. libdeflate decides what matters: it ignores the header's time and system.
#[test]
fn damage_is_found() {
    let mut rng = Rng(6);
    let data = rng.bases(20 * MAX_BLOCK_DATA);
    let file = compress(&data, LEVEL_1, threads(4));
    let block = blocks(&file)[0].0.size();
    let mut refused = 0;
    for i in 0..400 {
        // Every byte of the first header, and of the first footer and the header after it, then
        // anywhere.
        let at = match i {
            0..18 => i,
            18..48 => block - 26 + i,
            _ => rng.below(file.len()),
        };
        let bad = changed(&file, |f| f[at] ^= 1 << rng.below(8));
        let one = decompress(&bad, threads(1));
        assert!(decompress(&bad, threads(4)) == one, "byte {at}");
        let (streamed, found) = stream(&bad, 4);
        assert_eq!(found.is_ok(), one.is_ok(), "byte {at}");
        assert!(data.starts_with(&streamed), "byte {at}: wrong data");
        match one {
            Ok(out) => {
                assert!(out == data, "byte {at}: wrong data");
                assert!(libdeflate(&bad) == Ok(out), "byte {at}");
            }
            Err(_) => refused += 1,
        }
    }
    // All but the 6 bytes of each header that say nothing.
    assert!(refused >= 380, "{refused}");
}

/// The files of `ZFLATE_CORPUS`, as in the other tests: up to 64 MB of each.
#[test]
fn real_files() {
    let corpus = std::env::var("ZFLATE_CORPUS").unwrap_or_default();
    for path in corpus.split(':').filter(|p| !p.is_empty()) {
        let mut bytes = Vec::new();
        std::fs::File::open(path)
            .and_then(|f| f.take(64 << 20).read_to_end(&mut bytes))
            .unwrap_or_else(|e| panic!("{path}: {e}"));
        let mut used = 0;
        while let Some(block) = Block::split_from(&bytes[used..]).expect(path) {
            used += block.size();
        }
        bytes.truncate(used);
        let data = decompress(&bytes, threads(8)).expect(path);
        assert!(libdeflate(&bytes).as_ref() == Ok(&data), "{path}");
        assert!(stream(&bytes, 8).0 == data, "{path}");
        let file = compress(&data, LEVEL_1, threads(8));
        assert!(libdeflate(&file).as_ref() == Ok(&data), "{path}");
        assert!(stream(&file, 8).0 == data, "{path}");
    }
}

/// 64 KB of file can hold more than 40 MB of data: it comes out in parts as others do.
#[test]
fn data_that_compresses_well_comes_in_small_parts() {
    struct Parts(usize, usize);
    impl Write for Parts {
        fn write(&mut self, data: &[u8]) -> io::Result<usize> {
            assert_eq!(data.iter().position(|&b| b != 0), None);
            self.0 += data.len();
            self.1 = self.1.max(data.len());
            Ok(data.len())
        }
        fn flush(&mut self) -> io::Result<()> {
            Ok(())
        }
    }
    let data = vec![0; 40_000_000];
    let file = compress(&data, CompressionLevel::BEST, threads(4));
    assert!(file.len() < 1 << 16, "{} bytes", file.len());
    let mut parts = Parts(0, 0);
    let found = decompress_stream(&file[..], &mut parts, threads(4)).expect("no error");
    assert_eq!(found.len, data.len() as u64);
    assert_eq!(parts.0, data.len());
    assert!(parts.1 <= 8 * MAX_BLOCK_SIZE, "{} bytes", parts.1);
}
