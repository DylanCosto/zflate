//! BGZF: round trips on any number of threads, blocks that libdeflate reads as gzip, a file
//! taken in parts, and damaged and cut-off files, which must be told apart.

use std::num::NonZero;

use zflate::{
    CompressionError, CompressionLevel, Compressor, DecompressionError, Decompressor,
    bgzf::{
        Block, EOF_MARKER, MAX_BLOCK_DATA, MAX_BLOCK_SIZE, ParallelCompressor,
        ParallelDecompressor, compress, compress_block, decompress,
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
    let batch = 8 * MAX_BLOCK_DATA;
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
                }
            }
        }
    }
}

#[test]
fn any_number_of_threads_will_do() {
    let data = Rng(7).bases(300_000);
    let file = compress(&data, CompressionLevel::FASTEST, threads(1));
    let max = NonZero::<usize>::MAX;
    assert!(compress(&data, CompressionLevel::FASTEST, max) == file);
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
    let mut compressor = Compressor::new(CompressionLevel::FASTEST);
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
fn parts_give_the_same_file_and_data() {
    let data = Rng(4).bases(3_000_000);
    let level = CompressionLevel::FASTEST;
    let whole = compress(&data, level, threads(3));

    let mut compressor = ParallelCompressor::new(level, threads(3));
    let mut decompressor = ParallelDecompressor::new(threads(3));
    // The buffer is reused, and shrinks and grows: nothing of an earlier part may be left in it.
    let mut out = vec![0xaa; 100];
    let mut file = Vec::new();
    for part in data.chunks(11 * MAX_BLOCK_DATA) {
        compressor.compress(part, &mut out);
        file.extend_from_slice(&out);
    }
    file.extend_from_slice(&EOF_MARKER);
    assert!(file == whole);

    for part in [1000, 65_536, 700_001] {
        let (mut input, mut all) = (Vec::new(), Vec::new());
        for bytes in file.chunks(part) {
            input.extend_from_slice(bytes);
            let used = decompressor
                .decompress(&input, &mut out)
                .expect("whole blocks");
            all.extend_from_slice(&out);
            input.drain(..used);
        }
        assert_eq!(input, b"");
        assert!(all == data, "parts of {part}");
    }
    assert_eq!(decompressor.decompress(b"", &mut out), Ok(0));
    assert_eq!(out, b"");

    // It is as good as new after a damaged part.
    let bad = changed(&file, |f| f[1000] ^= 1);
    assert_eq!(decompressor.decompress(&bad, &mut out), Err(BAD));
    assert_eq!(decompressor.decompress(&file, &mut out), Ok(file.len()));
    assert!(out == data);
}

#[test]
fn a_cut_off_file_is_not_a_damaged_one() {
    let data = Rng(5).bases(100_000);
    let file = compress(&data, CompressionLevel::FASTEST, threads(1));
    let mut ends = vec![0];
    for (block, _) in blocks(&file) {
        ends.push(ends[ends.len() - 1] + block.size());
    }
    let mut out = Vec::new();
    let mut decompressor = ParallelDecompressor::new(threads(2));
    // Every length near a block's start or end, and some between.
    for len in (0..file.len())
        .filter(|len| len % 997 == 0 || ends.iter().any(|end| len.abs_diff(*end) < 40))
    {
        let whole = ends.iter().rfind(|&&end| end <= len).copied().expect("0");
        assert_eq!(
            decompressor.decompress(&file[..len], &mut out),
            Ok(whole),
            "{len}"
        );
        assert!(data.starts_with(&out));
        let expected = if whole == len {
            Ok(out.clone())
        } else {
            Err(BAD)
        };
        assert!(decompress(&file[..len], threads(2)) == expected, "{len}");
    }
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
    let mut compressor = Compressor::new(CompressionLevel::FASTEST);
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
    let mut compressor = Compressor::new(CompressionLevel::FASTEST);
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
    let file = compress(b"ACGT", CompressionLevel::FASTEST, threads(1));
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
    let file = compress(&data, CompressionLevel::FASTEST, threads(4));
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
    use std::io::Read;

    let corpus = std::env::var("ZFLATE_CORPUS").unwrap_or_default();
    for path in corpus.split(':').filter(|p| !p.is_empty()) {
        let mut bytes = Vec::new();
        std::fs::File::open(path)
            .and_then(|f| f.take(64 << 20).read_to_end(&mut bytes))
            .unwrap_or_else(|e| panic!("{path}: {e}"));
        let mut data = Vec::new();
        let used = ParallelDecompressor::new(threads(8))
            .decompress(&bytes, &mut data)
            .expect(path);
        assert!(libdeflate(&bytes[..used]).as_ref() == Ok(&data), "{path}");
        let file = compress(&data, CompressionLevel::FASTEST, threads(8));
        assert!(libdeflate(&file).as_ref() == Ok(&data), "{path}");
        assert!(
            decompress(&file, threads(8)).as_ref() == Ok(&data),
            "{path}"
        );
    }
}
