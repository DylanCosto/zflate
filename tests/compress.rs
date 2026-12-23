//! The compressor at every level and in every format: its output must decompress to the
//! input with zflate, libdeflate and zlib, fit in the bound, and fail cleanly in a buffer one
//! byte too small. Inputs are the real blocks in `data/vectors.bin` and made-up edge cases.

use std::io::Read;

use zflate::{
    CompressionError, CompressionLevel, Compressor, Decompressor, deflate_compress_bound,
    gzip_compress_bound, zlib_compress_bound,
};

static VECTORS: &[u8] = include_bytes!("data/vectors.bin");

/// The inflated data of the test vectors (real BGZF blocks among them).
fn vector_inputs() -> Vec<Vec<u8>> {
    let mut out = Vec::new();
    let mut rest = VECTORS;
    while let Some((_, r)) = rest.split_first() {
        let (zlen, r) = r.split_first_chunk::<4>().expect("compressed length");
        let (dlen, r) = r.split_first_chunk::<4>().expect("data length");
        let (_, r) = r.split_at(u32::from_le_bytes(*zlen) as usize);
        let (data, r) = r.split_at(u32::from_le_bytes(*dlen) as usize);
        out.push(data.to_vec());
        rest = r;
    }
    out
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

    fn bytes(&mut self, n: usize) -> Vec<u8> {
        (0..n).map(|_| self.next() as u8).collect()
    }
}

/// Text-like data: words from a small vocabulary, so matches of all lengths and offsets.
fn words(rng: &mut Rng, n: usize) -> Vec<u8> {
    const WORDS: [&str; 12] = [
        "the ", "chr20\t", "ACGT", "quality ", "read ", "\n", "60M ", "=\t", "GATTACA", "0/1:",
        "PASS;", "rs1234 ",
    ];
    let mut out = Vec::with_capacity(n + 16);
    while out.len() < n {
        out.extend_from_slice(WORDS[(rng.next() % WORDS.len() as u64) as usize].as_bytes());
    }
    out.truncate(n);
    out
}

/// Made-up inputs for the edge cases: sizes around the stored cutoffs, runs, periods around
/// the window size, incompressible data, and inputs long enough to move the window and to
/// split blocks.
fn synthetic_inputs() -> Vec<Vec<u8>> {
    let mut rng = Rng(0x9e37_79b9_7f4a_7c15);
    let mut v: Vec<Vec<u8>> = vec![Vec::new(), vec![7], b"abc".to_vec()];
    for n in [4, 5, 6, 7, 8, 9, 51, 52, 53, 56, 100, 258, 259, 1000] {
        v.push(words(&mut rng, n));
        v.push(rng.bytes(n));
    }
    v.push(vec![0; 100_000]);
    v.push(vec![b'A'; 65_280]);
    v.push(rng.bytes(65_280));
    v.push(rng.bytes(200_000));
    v.push(words(&mut rng, 65_280));
    v.push(words(&mut rng, 1_000_000));
    for period in [1, 2, 3, 4, 7, 258, 259, 300, 32_767, 32_768, 32_769, 40_000] {
        let unit = rng.bytes(period);
        v.push(unit.iter().copied().cycle().take(100_000).collect());
    }
    // Text, then noise, then text again: the block splitter should notice.
    let mut mixed = words(&mut rng, 30_000);
    mixed.extend(rng.bytes(30_000));
    mixed.extend(words(&mut rng, 30_000));
    mixed.extend(vec![0; 30_000]);
    v.push(mixed);
    v
}

#[derive(Clone, Copy, Debug)]
enum Format {
    Deflate,
    Zlib,
    Gzip,
}

fn compress(
    c: &mut Compressor,
    format: Format,
    data: &[u8],
    out: &mut [u8],
) -> Result<usize, CompressionError> {
    match format {
        Format::Deflate => c.deflate_compress(data, out),
        Format::Zlib => c.zlib_compress(data, out),
        Format::Gzip => c.gzip_compress(data, out),
    }
}

fn bound(format: Format, len: usize) -> usize {
    match format {
        Format::Deflate => deflate_compress_bound(len),
        Format::Zlib => zlib_compress_bound(len),
        Format::Gzip => gzip_compress_bound(len),
    }
}

/// Decompresses `z` with zflate, libdeflate, and (for zlib and gzip) zlib, checking each
/// gives `data`.
fn check_decodes(format: Format, z: &[u8], data: &[u8], what: &str) {
    let mut out = vec![0; data.len()];
    let mut d = Decompressor::new();
    let n = match format {
        Format::Deflate => d.deflate_decompress(z, &mut out),
        Format::Zlib => d.zlib_decompress(z, &mut out),
        Format::Gzip => d.gzip_decompress(z, &mut out),
    };
    assert_eq!(n, Ok(data.len()), "zflate, {what}");
    assert!(out == data, "zflate, {what}");

    let mut ld = libdeflater::Decompressor::new();
    out.fill(0);
    let n = match format {
        Format::Deflate => ld.deflate_decompress(z, &mut out),
        Format::Zlib => ld.zlib_decompress(z, &mut out),
        Format::Gzip => ld.gzip_decompress(z, &mut out),
    };
    assert_eq!(n.ok(), Some(data.len()), "libdeflate, {what}");
    assert!(out == data, "libdeflate, {what}");

    let mut zlib_out = Vec::new();
    match format {
        Format::Deflate => flate2::read::DeflateDecoder::new(z).read_to_end(&mut zlib_out),
        Format::Zlib => flate2::read::ZlibDecoder::new(z).read_to_end(&mut zlib_out),
        Format::Gzip => flate2::read::GzDecoder::new(z).read_to_end(&mut zlib_out),
    }
    .unwrap_or_else(|e| panic!("zlib, {what}: {e}"));
    assert!(zlib_out == data, "zlib, {what}");
}

/// A compressor for each level, with its name.
fn levels() -> Vec<(String, Compressor)> {
    (0..=12)
        .map(|level| {
            let c = Compressor::new(CompressionLevel::new(level).expect("level"));
            (format!("level {level}"), c)
        })
        .collect()
}

/// The level 1 of CPUs without AVX2, and the one of those with it, whichever this has.
fn other_level_1s() -> Vec<(String, Compressor)> {
    let ordinary = Compressor::try_new_ordinary_level_1().expect("memory");
    vec![
        ("ordinary level 1".into(), ordinary),
        #[cfg(feature = "fast-level1")]
        (
            "fast level 1".into(),
            Compressor::try_new_fast().expect("memory"),
        ),
    ]
}

/// Whether level 1 uses the fast parser here.
fn has_fast_level_1() -> bool {
    #[cfg(target_arch = "x86_64")]
    return !cfg!(feature = "force-portable")
        && is_x86_feature_detected!("avx2")
        && is_x86_feature_detected!("bmi1")
        && is_x86_feature_detected!("bmi2")
        && is_x86_feature_detected!("lzcnt")
        && is_x86_feature_detected!("popcnt");
    #[cfg(not(target_arch = "x86_64"))]
    false
}

fn round_trip(compressors: Vec<(String, Compressor)>, inputs: &[Vec<u8>], formats: &[Format]) {
    for (name, mut c) in compressors {
        for (i, data) in inputs.iter().enumerate() {
            for &format in formats {
                let what = format!("{name}, {format:?}, input {i} ({} bytes)", data.len());
                let mut out = vec![0; bound(format, data.len())];
                let n = compress(&mut c, format, data, &mut out)
                    .unwrap_or_else(|e| panic!("{what}: {e}"));
                check_decodes(format, &out[..n], data, &what);
                // One byte less must fail, and fail cleanly.
                let mut short = vec![0; n - 1];
                assert_eq!(
                    compress(&mut c, format, data, &mut short),
                    Err(CompressionError::InsufficientSpace),
                    "{what}, into {} bytes",
                    n - 1
                );
                // The output does not depend on the room it has.
                let mut exact = vec![0; n];
                assert_eq!(compress(&mut c, format, data, &mut exact), Ok(n), "{what}");
                assert!(exact == out[..n], "{what}");
            }
        }
    }
}

#[test]
fn synthetic_round_trips() {
    let compressors = levels().into_iter().chain(other_level_1s()).collect();
    round_trip(
        compressors,
        &synthetic_inputs(),
        &[Format::Deflate, Format::Zlib, Format::Gzip],
    );
}

/// Reusing the allocation for the rolling window must clear all live heads
/// when the next input switches back to the short-input layout and vice versa.
#[test]
fn switching_match_finder_layouts() {
    let mut data = Rng(0xB862_3BC3_2014_71F9).bytes(140_000);
    for byte in &mut data {
        *byte &= 7;
    }
    for level in 6..=9 {
        let level = CompressionLevel::new(level).expect("level");
        let mut reused = Compressor::new(level);
        let mut actual = vec![0; deflate_compress_bound(data.len())];
        let mut expected = actual.clone();
        for n in [65_535, 65_536, 900, 140_000, 65_495, 65_537, 65_535] {
            let input = &data[..n];
            let x = compress(&mut reused, Format::Deflate, input, &mut actual).expect("compress");
            let y = compress(
                &mut Compressor::new(level),
                Format::Deflate,
                input,
                &mut expected,
            )
            .expect("compress");
            assert!(actual[..x] == expected[..y], "level {level:?}, {n} bytes");
        }
    }
}

/// The experimental level 1's edges: chunk ends (every 4 KiB), lengths around them and around
/// the longest input it takes, matches that run through several chunks, matches at the
/// longest offset, incompressible chunks beside compressible ones, and candidates whose
/// bytes differ though the hash table says they agree.
#[cfg(feature = "fast-level1")]
#[test]
fn fast_level_1_edges() {
    let mut rng = Rng(0x517C_C1B7_2722_0A95);
    let noise = rng.bytes(65_536);
    let mut inputs = Vec::new();
    for len in [
        51, 52, 53, 63, 64, 65, 4095, 4096, 4097, 4098, 4099, 4100, 8191, 8193, 12_288, 16_383,
        16_384, 16_385, 20_481, 32_768, 61_441, 65_279, 65_280, 65_534, 65_535, 65_536,
    ] {
        inputs.push(vec![0; len]);
        inputs.push(noise[..len].to_vec());
        inputs.push(noise.iter().map(|b| b & 3).take(len).collect());
        inputs.push(noise[..300].iter().copied().cycle().take(len).collect());
    }
    // Copies at offsets around the window's 32,768.
    for offset in [32_766, 32_767, 32_768, 32_769] {
        inputs.push(
            noise[..offset]
                .iter()
                .copied()
                .cycle()
                .take(65_535)
                .collect(),
        );
    }
    // Chunks of noise, zeros and text by turns, so that blocks split at every chunk they can.
    let text = words(&mut rng, 4096);
    let mut data = Vec::new();
    for i in 0..16 {
        match i % 3 {
            0 => data.extend(&noise[i * 4096..][..4096]),
            1 => data.extend([0; 4096]),
            _ => data.extend(&text),
        }
    }
    data.truncate(65_535);
    inputs.push(data);
    // Four zeros hash to 0 with tag 0, as an empty table entry does, wherever they are.
    let mut data = noise[..30_000].to_vec();
    data[20_000..20_004].fill(0);
    inputs.push(data);
    round_trip(other_level_1s(), &inputs, &[Format::Deflate]);
}

/// Lines as in a VCF of 500 genotypes, four bytes each and one in 150 not `0|0`. A hash table of
/// odd positions only made this three times as large as level 1 does. The separators are not
/// VCF's, with which the parser for variants would get them.
#[cfg(feature = "fast-level1")]
#[test]
fn fast_level_1_finds_genotypes() {
    let mut rng = Rng(0x6A09_E667_F3BC_C908);
    let mut data = Vec::new();
    while data.len() < 65_000 {
        let pos = 10_519_000 + rng.next() % 1000;
        let count = rng.next() % 300;
        data.extend(format!("chr22\t{pos}\t22:{pos}:G:T\tG\tT\t.\t.\tAC={count}\tGT").bytes());
        for _ in 0..500 {
            data.extend(match rng.next() % 300 {
                0 => b"_0-1",
                1 => b"_1-0",
                _ => b"_0-0",
            });
        }
        data.push(b'\n');
    }
    data.truncate(65_000);
    let mut out = vec![0; deflate_compress_bound(data.len())];
    let mut level_1 = Compressor::try_new_ordinary_level_1().expect("memory");
    let mut fast = Compressor::try_new_fast().expect("memory");
    let [level_1, fast] = [&mut level_1, &mut fast]
        .map(|c| compress(c, Format::Deflate, &data, &mut out).expect("room"));
    assert_ne!(fast, level_1, "the fast parser was not used");
    assert!(
        fast < level_1 * 5 / 4,
        "{fast} bytes, and {level_1} at level 1"
    );
}

/// Variants have a parser of their own in the experimental level 1. Whatever came before, each
/// output is the same from a new compressor, and variants' are smaller than from the ordinary one.
#[cfg(feature = "fast-level1")]
#[test]
fn fast_level_1_on_variants_and_reads() {
    let mut rng = Rng(0xBB67_AE85_84CA_A73B);
    let mut vcf = Vec::new();
    while vcf.len() < 65_280 {
        let (pos, depth) = (rng.next() % 100_000_000, rng.next() % 60);
        vcf.extend(
            format!("chr7\t{pos}\t.\tC\tT\t50\tPASS\tDP={depth}\tGT:DP\t0/1:{depth}\n").bytes(),
        );
    }
    vcf.truncate(65_280);
    // Packed bases, then qualities.
    let mut reads = Vec::new();
    while reads.len() < 65_280 {
        reads.extend((0..5000).map(|_| 16 << (rng.next() % 4) | 1 << (rng.next() % 4)));
        reads.extend((0..10_000).map(|_| 10 + (rng.next() % 6 * (rng.next() % 6)) as u8));
    }
    reads.truncate(65_280);

    let new_fast = || Compressor::try_new_fast().expect("memory");
    let output = |c: &mut Compressor, data: &[u8]| {
        let mut out = vec![0; deflate_compress_bound(data.len())];
        let n = compress(c, Format::Deflate, data, &mut out).expect("room");
        out.truncate(n);
        check_decodes(Format::Deflate, &out, data, "fast level 1");
        out
    };
    let mut fast = new_fast();
    let mut level_1 = Compressor::try_new_ordinary_level_1().expect("memory");
    for data in [&vcf, &reads, &reads, &vcf, &vcf, &reads, &vcf] {
        let out = output(&mut fast, data);
        // Level 1 is one or the other.
        let default = output(
            &mut Compressor::new(CompressionLevel::new(1).expect("level")),
            data,
        );
        let ordinary = output(&mut level_1, data);
        assert!(default == if has_fast_level_1() { &out } else { &ordinary }[..]);
        assert!(
            out == output(&mut new_fast(), data),
            "depends on earlier inputs"
        );
        assert!(out != ordinary);
        if data == &vcf {
            let lens = [out.len(), ordinary.len()];
            assert!(lens[0] < lens[1], "{lens:?}");
        }
    }
}

/// Inputs over 65,535 bytes get the ordinary level 1 from the experimental one, whatever it
/// compressed before.
#[cfg(feature = "fast-level1")]
#[test]
fn fast_level_1_long_inputs() {
    let text = words(&mut Rng(0x2545_F491_4F6C_DD1D), 200_000);
    let mut fast = Compressor::try_new_fast().expect("memory");
    let mut level_1 = Compressor::try_new_ordinary_level_1().expect("memory");
    let mut out = [(); 2].map(|()| vec![0; deflate_compress_bound(text.len())]);
    for len in [65_536, 1000, 200_000, 65_535, 131_072] {
        let data = &text[..len];
        let n = compress(&mut fast, Format::Deflate, data, &mut out[0]).expect("room");
        check_decodes(Format::Deflate, &out[0][..n], data, "fast level 1");
        if len > 65_535 {
            let m = compress(&mut level_1, Format::Deflate, data, &mut out[1]).expect("room");
            assert!(out[0][..n] == out[1][..m], "{len} bytes");
        }
    }
}

#[test]
fn real_block_round_trips() {
    // The vectors repeat the same blocks in three formats; once each is enough.
    let inputs = vector_inputs();
    let mut seen = std::collections::HashSet::new();
    let inputs: Vec<Vec<u8>> = inputs
        .into_iter()
        .filter(|d| seen.insert(d.clone()))
        .collect();
    let compressors = levels().into_iter().chain(other_level_1s()).collect();
    round_trip(compressors, &inputs, &[Format::Deflate]);
}

/// A buffer too small for the first of many stored blocks fails cleanly, however many
/// follow. Level 0 once kept each failed block's header bits, and panicked when more than
/// 21 had failed and a short last block fit.
#[test]
fn stored_blocks_fail_cleanly_in_a_small_buffer() {
    let data = vec![0; 21 * usize::from(u16::MAX) + 10];
    let mut c = Compressor::new(CompressionLevel::new(0).expect("level"));
    for format in [Format::Deflate, Format::Zlib, Format::Gzip] {
        for len in [0, 1, 23, 100, 65_535, data.len()] {
            let mut out = vec![0; len];
            assert_eq!(
                compress(&mut c, format, &data, &mut out),
                Err(CompressionError::InsufficientSpace),
                "{format:?} into {len} bytes"
            );
        }
    }
}

/// The output is about as small as libdeflate's at each level: every input within 1% (and
/// a few bytes, for tiny ones), and all of them together within 0.2%. Checking only the
/// total once let a table error that cost 3% on VCF text through.
///
/// Level 1 on a CPU with AVX2 has another parser, and one input, a block of BAM, is 4.1%
/// larger: it gets 5%, and the same 0.2% for all together. The level 1 of other CPUs is
/// checked on every CPU, to 1%.
///
/// Levels 2 to 5 are the exceptions. Level 5 searches less deeply than libdeflate's and takes no 3-byte
/// matches, for 23-26% more speed on real BAMs and 22-42% on other files, at -1% to +1.5%
/// size on them. Small synthetic inputs, like the repetitive text here, can lose more; it
/// gets 3%. Levels 3 and 4 do the same with shallower searches still: at most 0.1% larger on
/// real BAMs, but 8% on that text, so they get 9%. Level 2 is 3.5% larger on it, and gets 4%.
#[test]
fn sizes_track_libdeflate() {
    let mut inputs = vector_inputs();
    let mut seen = std::collections::HashSet::new();
    inputs.retain(|d| seen.insert(d.clone()));
    let mut rng = Rng(42);
    inputs.push(words(&mut rng, 1_000_000));
    let ordinary = Compressor::try_new_ordinary_level_1().expect("memory");
    let compressors = (0..=12)
        .map(|level| {
            (
                level,
                Compressor::new(CompressionLevel::new(level).expect("level")),
            )
        })
        .chain([(1, ordinary)]);
    for (i, (level, mut c)) in compressors.enumerate() {
        let fast = i == 1 && has_fast_level_1();
        let mut lc = libdeflater::Compressor::new(
            libdeflater::CompressionLvl::new(i32::from(level)).expect("level"),
        );
        let (mut ours, mut theirs) = (0, 0);
        let (per_input, total) = match level {
            _ if fast => (1.05, 1.002),
            2 => (1.04, 1.04),
            3 | 4 => (1.09, 1.08),
            5 => (1.03, 1.03),
            _ => (1.01, 1.002),
        };
        for (i, data) in inputs.iter().enumerate() {
            let mut out = vec![0; deflate_compress_bound(data.len())];
            let n = c.deflate_compress(data, &mut out).expect("fits");
            let m = lc.deflate_compress(data, &mut out).expect("fits");
            assert!(
                n as f64 <= m as f64 * per_input + 8.0,
                "level {level}, input {i} ({} bytes): {n} bytes against libdeflate's {m}",
                data.len()
            );
            ours += n;
            theirs += m;
        }
        let ratio = ours as f64 / theirs as f64;
        eprintln!(
            "level {level}: {ours} bytes, libdeflate {theirs}, {:.3}%",
            100.0 * ratio
        );
        assert!(
            ratio < total,
            "level {level}: {ours} bytes against libdeflate's {theirs}"
        );
    }
}
