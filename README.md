# zflate

A pure-Rust DEFLATE (RFC 1951), zlib (RFC 1950) and gzip (RFC 1952) codec, ported from
[libdeflate](https://github.com/ebiggers/libdeflate) and tuned for genomics data, long reads
first: the BGZF blocks of BAM, BCF and bgzipped VCF files, and CRAM's gzip blocks.

- **Faster than libdeflate 1.27.1 on BAM**, on one core of an Intel CPU with AVX2: 1.13 to 1.18 times at
  decompression, and 2.2 to 2.8 times at compression level 1 ([speed](#speed)).
- **BGZF on every core**: the [`bgzf`](#bgzf-files) module reads and writes whole files, faster
  than `bgzip`.
- **libdeflate's API**: whole buffers in, whole buffers out, at levels 0 to 12.
- **No C code and no dependencies.** CPU features are detected at run time.

## Install

zflate is a library, for Rust 1.91 or later:

```sh
cargo add zflate
```

[API documentation](https://docs.rs/zflate)

## Use

| You have | Use |
|---|---|
| A BAM, BCF or bgzipped file | [`bgzf::decompress_stream`, `bgzf::compress_stream`](#bgzf-files) |
| BGZF blocks, and threads of your own | `bgzf::Block`, `bgzf::compress_block` |
| A gzip member, a zlib stream or raw DEFLATE in memory | [`Decompressor`, `Compressor`](#buffers) |

### BGZF files

The `bgzf` module does what `bgzip` does, on one thread or several:

```rust
use std::{fs::File, thread::available_parallelism};
use zflate::{CompressionLevel, bgzf};

fn main() -> Result<(), Box<dyn std::error::Error>> {
    let threads = available_parallelism()?;

    let (bam, raw) = (File::open("reads.bam")?, File::create("reads.raw")?);
    let found = bgzf::decompress_stream(bam, raw, threads)?;
    if !found.has_eof_marker {
        eprintln!("reads.bam may be cut off");
    }

    let (raw, bam) = (File::open("reads.raw")?, File::create("again.bam")?);
    bgzf::compress_stream(raw, bam, CompressionLevel::default(), threads)?;
    Ok(())
}
```

- Any `Read` and `Write` will do, without buffers of their own, for files of any size: it takes a
  few MB of memory for each thread. To use the data rather than store it, implement `Write`.
- `bgzf::compress` and `bgzf::decompress` do the same in memory.
- The number of threads does not change the output.
- There are no indexes, seeking or records here. For those, see
  [pasta](https://github.com/DylanCosto/pasta), which uses zflate.

To try it on a file, from a copy of this repository:

```sh
cargo run --release --example bgzf -- decompress reads.bam reads.raw
cargo run --release --example bgzf -- compress reads.raw again.bam
```

### Buffers

```rust
use zflate::{CompressionLevel, Compressor, Decompressor, deflate_compress_bound};

fn main() -> Result<(), Box<dyn std::error::Error>> {
    let data = b"ACGTTGCA".repeat(1000);

    let mut compressor = Compressor::new(CompressionLevel::default());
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
  than panicking if the allocation fails.
- `Decompressor::deflate_decompress_batch` takes several independent streams, such as a
  file's BGZF blocks. On 64-bit Arm it decodes two at a time.

## Choosing a level

**The default is level 1**, for speed on long reads. Before 1.1.0, `CompressionLevel::default()` was
level 6, as libdeflate's is. For smaller files, ask for another:

```rust
let level = zflate::CompressionLevel::new(6).expect("0 to 12");
```

What level 1 costs in size depends on the data. In blocks of 65,280 bytes, on a CPU with AVX2:

| Data | Level 1 against level 6 |
|---|---:|
| PacBio HiFi BAM | 7% larger |
| Nanopore BAM | 7% larger |
| Illumina BAM | 20% larger |
| A program file | 23% larger |
| A list of words | 32% larger |
| BCF | 27% larger |
| A CSV file | 44% larger |

| Level | Method | Size against libdeflate's |
|---|---|---|
| 0 | stored blocks | the same |
| 1 | hash table, greedy | within 0.1%, slightly smaller; with AVX2, see below |
| 2 | hash chains, lazy, tuned for speed | −1.6% on Illumina BAM, −8% to −3% on BCF and VCF; long reads: see below |
| 3 | hash chains, lazy, tuned for speed | −1.3% to +0.1% on BAM, −8% to +2.2% on BCF and VCF |
| 4 | hash chains, lazy, tuned for speed | −0.9% to +0.1% on BAM, −0.6% to +3.3% on BCF and VCF |
| 5 | hash chains, lazy, tuned for speed | −1% to +1.5% on BAM, BCF and VCF |
| 6–9 | hash chains, lazy | within 0.05%; with AVX2, see below |
| 10–12 | near-optimal parsing | within 0.05% |

**Levels 1 to 9 depend on the CPU.** On x86-64 CPUs with AVX2, inputs up to 65,535 bytes, such as BGZF
blocks, are compressed in other ways. What the bytes decompress to is the same on every CPU, but the
compressed bytes are not.

*Levels 2 to 9* write each 2 KiB with matches or as literals alone, whichever is smaller: levels 2 to 5
if the input looks like long reads, and levels 6 to 9 always. A compressor takes about 0.6 MB more. Their
sizes and speeds are in the [benchmarks](docs/BENCHMARKS.md#every-level-against-libdeflate).

*Level 1* has two parsers of its own there. One is for BCF and VCF, or text with as many separators:
1.2 to 1.8 times as fast as the level 1 of other CPUs, and between 17% smaller and 1.2% larger. The
other is for everything else, and made for long reads. It has costs:

- Against the level 1 of other CPUs, long-read BAMs are 6–11% smaller, except one of Nanopore
  reads with binned qualities: 2% smaller as a whole, but 6% larger in the part timed. Illumina
  BAM is about 9% larger, a CSV file 7%, a program 14% and a list of words 26%. Very repetitive
  data can grow more.
- A compressor takes about 1.6 MB, not 1.06 MB.

**Level 5** searches less deeply than libdeflate's and takes no 3-byte matches: on BAM, BCF and
VCF it is 1.1–1.5 times as fast as libdeflate 1.27.1's level 5, at about the same size. Other data
can grow more: CRAM's gzip blocks from unaligned HiFi reads came out 8.8% larger than
libdeflate's level 5 ([benchmarks](docs/LONG-READ-CODECS.md)). Levels 3 and 4 work the same
way with shallower searches. On FASTA, and without AVX2 on FASTQ and SAM text of long reads,
level 4 was 1.4–2 times as fast as libdeflate's and 4–7% larger
([results](docs/COMPRESSOR-PLAN.md#levels-3-and-4-parse-lazily-too)).

**Levels 6–9** allocate 448 KiB of match tables per compressor on x86-64.

## Speed

On BAM, against libdeflate 1.27.1 and ISA-L 2.32.1, on an Intel CPU with AVX2 and without AVX-512. Other
file types, every level and other CPUs are in [`docs/BENCHMARKS.md`](docs/BENCHMARKS.md).

### One core

Compression at level 1, in blocks of 64 KiB as BGZF's, in MiB/s:

| | zflate | libdeflate | ISA-L | zflate's size against libdeflate's | against ISA-L's |
|---|---:|---:|---:|---:|---:|
| Nanopore BAM | **639** | 225 | 503 | 7.3% smaller | 8.7% smaller |
| HiFi BAM | **717** | 266 | 544 | 11.6% smaller | 13.9% smaller |
| Illumina BAM | **981** | 434 | 858 | 8.7% larger | 0.2% smaller |

Decompression of BGZF blocks, without the CRC, in GiB/s:

| | zflate | libdeflate | ISA-L |
|---|---:|---:|---:|
| Nanopore BAM | **1.01** | 0.85 | 0.69 |
| HiFi BAM | **1.15** | 1.02 | 0.77 |
| Illumina BAM | **2.38** | 2.04 | 1.50 |
| Nanopore BAM, by zflate at level 1 | **0.96** | 0.86 | 0.67 |
| HiFi BAM, by zflate at level 1 | **1.15** | 1.03 | 0.78 |

### Whole files

[`examples/bgzf.rs`](examples/bgzf.rs) against `bgzip -@` of htslib 1.24, which uses libdeflate. Seconds
for a BAM of 789 MB uncompressed (ONT) and one of 417 MB (HiFi), in memory:

| | Threads | ONT: zflate | bgzip | HiFi: zflate | bgzip |
|---|---:|---:|---:|---:|---:|
| Decompression | 1 | **0.80** | 1.11 | **0.37** | 0.51 |
| | 8 | **0.13** | 0.17 | **0.059** | 0.080 |
| | 16 | **0.10** | 0.13 | **0.047** | 0.063 |
| Compression, level 1 | 1 | **1.31** | 3.45 | **0.65** | 1.61 |
| | 8 | **0.22** | 0.52 | **0.12** | 0.25 |
| | 16 | **0.19** | 0.43 | **0.10** | 0.22 |

The level 1 files are 8% (ONT) and 10% (HiFi) smaller than bgzip's.

### Measure it yourself

```sh
# Decompression against libdeflate, on one core.
cargo run --release --example compare -- reads.bam
# Level 1 against libdeflate, on one core.
cargo run --release --example compress -- compare reads.bam 1
```

[`benches/isal`](benches/isal/README.md) compares level 1 with ISA-L.

## Features

`branchless`, on by default, decodes with a branch-free decoder on x86-64 CPUs with AVX2 and
BMI2. On the BAM files measured it is 5–40% faster than zflate's ordinary decoder, which still
decodes data that compresses more than 8:1, and everything on other CPUs. The results and
errors are the same. It adds about 72 KB to each `Decompressor`. To leave it out, set
`default-features = false`:

```toml
zflate = { version = "1.2", default-features = false }
```

`fast-level1`, off by default, adds `Compressor::try_new_fast`, which gives the bytes that
level 1 gives on x86-64 CPUs with AVX2 on every CPU. Without AVX2 it is often slower than the
level 1 those CPUs have
([results](docs/COMPRESSOR-PLAN.md#an-experimental-level-1-for-bam-fast-level1)).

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
