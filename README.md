# zflate

A pure-Rust DEFLATE (RFC 1951), zlib (RFC 1950) and gzip (RFC 1952) codec, ported from
[libdeflate](https://github.com/ebiggers/libdeflate) and tuned for genomics data: the BGZF
blocks of BAM, BCF and bgzipped VCF files, and CRAM's gzip blocks.

- **libdeflate's API**: whole buffers in, whole buffers out, no streaming. That is all BGZF
  and CRAM need, and it spares the decoder a streaming inflater's bookkeeping.
- **BGZF on every core**: the [`bgzf`](#bgzf) module finds, compresses and decompresses a
  file's blocks, on as many threads as you give it.
- **BGZF decompression** tuned for x86-64 and Apple silicon. The
  [performance log](docs/PERFORMANCE-LOG.md#515-x86-64-bgzf-comparison-with-libdeflate-127)
  compares seven inputs with libdeflate 1.27 on x86-64, including the cases where it wins.
- **Compression at libdeflate's sizes**, at levels 0 to 12, with level 5 tuned for speed, and
  on x86-64 CPUs with AVX2 [level 1 too](#levels), mostly for long reads.
- **No C code and no dependencies.** CPU features are detected at run time.

## Use

Add [zflate](https://crates.io/crates/zflate) to your Rust project with Rust 1.91
or later. It is a library. The example below runs as `src/main.rs` in a binary project.

```sh
cargo add zflate@1.1.0
```

[API documentation](https://docs.rs/zflate/1.1.0/zflate/)

```rust
use zflate::{CompressionLevel, Compressor, Decompressor, deflate_compress_bound};

fn main() -> Result<(), Box<dyn std::error::Error>> {
    let data = b"ACGTTGCA".repeat(1000);

    let mut compressor = Compressor::new(CompressionLevel::new(5).expect("0 to 12"));
    let mut compressed = vec![0; deflate_compress_bound(data.len())];
    let len = compressor.deflate_compress(&data, &mut compressed)?;
    compressed.truncate(len);

    let mut decompressor = Decompressor::new();
    let mut out = vec![0; data.len()];
    let len = decompressor.deflate_decompress(&compressed, &mut out)?;
    assert_eq!(out[..len], data);
    Ok(())
}
```

- `zlib_compress` / `zlib_decompress` and `gzip_compress` / `gzip_decompress` wrap the
  same codecs; `crc32` and `adler32` are exported too.
- A buffer of the `*_compress_bound` length always fits. A smaller one may fail with
  `CompressionError::InsufficientSpace`.
- The decompressor writes into a buffer you size: BGZF's and gzip's trailers give the
  length.
- Keep one `Compressor` per level and one `Decompressor` per thread, and reuse them: their
  tables are allocated once. Both are `Send` and `Sync`. `try_new` returns an error rather
  than aborting if the allocation fails.
- `Decompressor::deflate_decompress_batch` takes several independent streams, such as a
  file's BGZF blocks. On 64-bit Arm it decodes two at a time.

## BGZF

The `bgzf` module, new in 1.2.0, reads and writes BAM, BCF and bgzipped VCF files as `bgzip`
does, on one thread or several. The threads are the standard library's.

```rust
use std::{fs::File, thread::available_parallelism};
use zflate::{CompressionLevel, bgzf};

fn main() -> Result<(), Box<dyn std::error::Error>> {
    let threads = available_parallelism()?;
    let (bam, raw) = (File::open("reads.bam")?, File::create("reads.raw")?);
    bgzf::decompress_stream(bam, raw, threads)?;
    let (raw, bam) = (File::open("reads.raw")?, File::create("again.bam")?);
    bgzf::compress_stream(raw, bam, CompressionLevel::FASTEST, threads)?;
    Ok(())
}
```

- `compress_stream` and `decompress_stream` take a file of any size, from any `Read` to any
  `Write`, in a few MB of memory for each thread.
- `compress` and `decompress` take a whole file in memory.
- `Block` and `compress_block` take one block, for a thread pool of your own.
- The number of threads does not change the output. The CPU can, at [level 1](#levels).
- It has no indexes or seeking. For those, and for the records in the files, see
  [pasta](https://github.com/DylanCosto/pasta), which uses zflate.

[`examples/bgzf.rs`](examples/bgzf.rs) against `bgzip -@` of htslib 1.24, which uses libdeflate:
seconds for a BAM of 789 MB uncompressed (ONT) and one of 417 MB (HiFi), read from memory and
written to `/dev/null`, on an i5-12600K (6 fast cores and 4 slow ones, 16 hardware threads).

| | Threads | ONT: zflate | bgzip | HiFi: zflate | bgzip |
|---|---:|---:|---:|---:|---:|
| Decompression | 1 | 0.84 | 1.12 | 0.38 | 0.52 |
| | 8 | 0.13 | 0.17 | 0.063 | 0.082 |
| | 16 | 0.11 | 0.14 | 0.055 | 0.071 |
| Compression, level 1 | 1 | 1.32 | 3.48 | 0.65 | 1.63 |
| | 8 | 0.23 | 0.55 | 0.12 | 0.26 |
| | 16 | 0.21 | 0.46 | 0.11 | 0.22 |

Its level 1 files were 8% (ONT) and 10% (HiFi) smaller than bgzip's. A disk slower than the
decompression makes both take as long as the disk does.

## Features

`branchless`, on by default, decodes with a branch-free decoder on x86-64 CPUs with AVX2 and
BMI2. On the BAM files measured it is 5–40% faster than zflate's ordinary decoder, which still
decodes data that compresses more than 8:1, and everything on other CPUs. The results and
errors are the same. It adds about 22 KB to each `Decompressor`. It is new in 1.1.0. To leave
it out, set `default-features = false`:

```toml
zflate = { version = "1.1", default-features = false }
```

`fast-level1`, off by default, adds `Compressor::try_new_fast`, which gives the bytes that
level 1 gives on x86-64 CPUs with AVX2 on every CPU. Without AVX2 it is often slower than the
level 1 those CPUs have. It is new in 1.1.0
([results](docs/COMPRESSOR-PLAN.md#an-experimental-level-1-for-bam-fast-level1)).

## Levels

| Level | Method | Size against libdeflate's |
|---|---|---|
| 0 | stored blocks | the same |
| 1 | hash table, greedy | within 0.1%, slightly smaller; with AVX2, see below |
| 2–4 | hash chains, greedy | within 0.05% |
| 5 | hash chains, lazy, tuned for speed | −1% to +1.5% on BAM, BCF and VCF |
| 6–9 | hash chains, lazy | within 0.05% |
| 10–12 | near-optimal parsing | within 0.05% |

On x86-64 CPUs with AVX2, level 1 has another parser for inputs up to 65,535 bytes, such as
BGZF blocks, unless they look like BCF or VCF. On eight PacBio and Nanopore BAMs, on an
i5-12600K, it was 1.9–2.5 times as fast as the level 1 of other CPUs and 1.04–1.45 times as
fast as ISA-L's level 1, with smaller output than ISA-L's. ISA-L also has AVX-512 code, which
that CPU cannot run, so the comparison says nothing about a CPU with AVX-512. On an AMD Ryzen 9
9950X, a tester reports about 3 times the speed of libdeflate on two PacBio and Nanopore BAMs,
with output about 3% smaller. It has costs:

- The compressed bytes depend on the CPU. What they decompress to does not.
- Illumina BAM is about 9% larger. The long-read BAMs were 6–11% smaller, except one of Nanopore
  reads with binned qualities: 2% smaller as a whole, but 6% larger in the part timed.
- A compressor takes about 1.6 MB, not 1.06 MB.

Level 5 searches less deeply than libdeflate's and takes no 3-byte matches: on BAM, BCF and
VCF it is 1.2–1.8 times as fast as libdeflate's level 5, at about the same size. Other data
can grow more: CRAM's gzip blocks from unaligned HiFi reads came out 8.8% larger than
libdeflate's level 5 ([benchmarks](docs/LONG-READ-CODECS.md)).

On x86-64, levels 6–9 allocate 448 KiB of match tables per compressor
(previously 256 KiB). Inputs up to 65,535 bytes can overlap two chain
searches. Longer inputs use the rolling window in the same allocation.
Budget for one allocation per concurrent compressor.

## Speed

The largest gains over libdeflate 1.26, one core, on the BGZF blocks of public genomics files
(an Intel Xeon Gold 5418Y, and an Apple M4 Pro where noted):

| | Data | zflate / libdeflate |
|---|---|---:|
| Decompression | bgzipped VCF | 1.7–1.9× |
| | long-read BAM, M4 Pro, two blocks at a time | up to 1.5× |
| | long-read BAM | up to 1.26× |
| | BCF | up to 1.24× |
| Compression, level 1 | BCF | 2.2–2.3× |
| Compression, level 5 | VCF | up to 1.8× |
| | BCF | 1.7× |

[`docs/BENCHMARKS.md`](docs/BENCHMARKS.md) has every result, per file and level, including where
zflate is slower; [`docs/PERFORMANCE-LOG.md`](docs/PERFORMANCE-LOG.md) records how they were
measured and every change tried on the way.

The x86-64 decompression rows are the ordinary decoder's; the branch-free one's are in the
[performance log](docs/PERFORMANCE-LOG.md#518-a-branch-free-decoder-x86-64).

## Safety and testing

The hot loops use `unsafe` for unchecked loads and SIMD intrinsics, each covered by a
`SAFETY` comment that gives its proof. The checks:

- **Round trips** at every level and in every format through zflate, libdeflate and zlib.
- **Differential tests against libdeflate**: the same accept/reject decision on about 650,000
  damaged streams, and the same output on real blocks.
- **Guard pages** around inputs and outputs.
- **AddressSanitizer** and **Miri** runs.
- **Fuzz targets** for both directions (`fuzz/`, with cargo-fuzz).
- **Every block of eleven whole BAMs** (16.4 million blocks) decoded and checked against
  its CRC.

Tests that need real BGZF files read them from `ZFLATE_CORPUS`, a `:`-separated list of
BAM, BCF or bgzipped files; without it, they skip that part. The benchmarks (`cargo bench`)
need it too.

## Minimum Rust version

1.91.

## Licence

MIT ([`LICENSE`](LICENSE)). zflate is derived from libdeflate, whose MIT licence
is in [`NOTICE`](NOTICE).
