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

The `bgzf` module, new in 1.1.0, does what `bgzip` does, on one thread or several:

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
if the input looks like long reads, and levels 6 to 9 always. A compressor takes about 0.6 MB more. The
[table below](#every-level-against-libdeflate) has their sizes and speeds.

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

Measured on an Intel CPU with AVX2 and without AVX-512, on public files: Nanopore (ONT), PacBio HiFi and
Illumina BAMs, a BCF and a bgzipped VCF of one sample, and a BCF and a bgzipped VCF of the 1000 Genomes
Project's many samples. The others are libdeflate 1.27.1, ISA-L 2.32.1, zlib-ng 2.3.3 and zlib-rs 0.6.10.

### One core

Compression at level 1, in blocks of 64 KiB as BGZF's, in MiB/s. The fastest is in bold:

| | zflate | libdeflate | ISA-L | zlib-ng | zlib-rs | zflate's size against libdeflate's | against ISA-L's |
|---|---:|---:|---:|---:|---:|---:|---:|
| Nanopore BAM | **639** | 225 | 503 | 283 | 268 | 7.3% smaller | 8.7% smaller |
| HiFi BAM | **717** | 266 | 544 | 355 | 331 | 11.6% smaller | 13.9% smaller |
| Illumina BAM | **981** | 434 | 858 | 586 | 536 | 8.7% larger | 0.2% smaller |
| BCF, one sample | 1154 | 795 | **1422** | 1127 | 989 | 5.6% smaller | 6.7% smaller |
| VCF, one sample | 1183 | 777 | **1828** | 1135 | 977 | 17.8% smaller | 12.1% smaller |
| BCF, cohort | 1288 | 477 | **1754** | 1515 | 1102 | 0.4% larger | 9.5% smaller |
| VCF, cohort | 1761 | 926 | **2478** | 1737 | 1254 | 6.6% smaller | 16.3% smaller |
| A program's source | 387 | 287 | **555** | 324 | 286 | 1.9% larger | 4.3% smaller |

ISA-L also has AVX-512 code, which this CPU cannot run, so this says nothing about a CPU with
AVX-512.

Decompression of BGZF blocks, in GiB/s:

| | zflate | libdeflate | ISA-L | zlib-ng | zlib-rs |
|---|---:|---:|---:|---:|---:|
| Nanopore BAM | **1.01** | 0.85 | 0.69 | 0.45 | 0.45 |
| HiFi BAM | **1.15** | 1.02 | 0.77 | 0.51 | 0.49 |
| Illumina BAM | **2.38** | 2.04 | 1.50 | 1.17 | 0.93 |
| Nanopore BAM, by zflate at level 1 | **0.96** | 0.86 | 0.67 | 0.37 | 0.44 |
| HiFi BAM, by zflate at level 1 | **1.15** | 1.03 | 0.78 | 0.41 | 0.48 |
| BCF, one sample | **4.40** | 3.61 | 2.46 | 2.59 | 2.09 |
| VCF, one sample | 4.94 | **4.95** | 4.02 | 3.27 | 2.64 |
| BCF, cohort | **4.65** | 3.58 | 2.07 | 2.67 | 2.19 |
| VCF, cohort | **7.36** | 4.96 | 3.73 | 4.88 | 1.88 |

These speeds leave out the CRC.

### Every level against libdeflate

zflate's speed as a multiple of libdeflate 1.27.1's at the same level, and its size against
libdeflate's, on a CPU with AVX2:

| Level | Nanopore BAM | HiFi BAM | Illumina BAM | BCF | VCF | Source text |
|---|---:|---:|---:|---:|---:|---:|
| 1 | 2.83×, −7.3% | 2.70×, −11.6% | 2.26×, +8.7% | 1.45×, −5.6% | 1.52×, −17.8% | 1.35×, +1.9% |
| 2 | 1.53×, −0.5% | 1.52×, −10.0% | 1.01×, −1.6% | 1.22×, −3.5% | 1.24×, −8.2% | 0.96×, −2.2% |
| 3 | 1.58×, −0.1% | 1.62×, −9.0% | 1.07×, −0.6% | 1.33×, −2.4% | 1.30×, −7.7% | 1.07×, −1.0% |
| 4 | 1.06×, −3.9% | 1.20×, −9.1% | 1.13×, −0.4% | 1.37×, +3.3% | 1.29×, +1.5% | 1.02×, −0.8% |
| 5 | 1.16×, −3.5% | 1.18×, −8.8% | 1.26×, +1.0% | 1.51×, +1.5% | 1.47×, +1.4% | 1.11×, +0.6% |
| 6 | 1.06×, −3.6% | 1.12×, −8.7% | 1.12×, +0.4% | 1.35×, −0.8% | 1.35×, −0.2% | 1.08×, −0.1% |
| 7 | 1.00×, −3.3% | 1.10×, −8.5% | 0.98×, −0.3% | 0.94×, −1.1% | 0.92×, −0.4% | 0.91×, −0.6% |
| 8 | 1.00×, −2.9% | 1.08×, −8.3% | 0.99×, −0.2% | 0.94×, −1.1% | 0.94×, −0.4% | 0.97×, −0.6% |
| 9 | 0.96×, −2.8% | 1.06×, −8.2% | 0.98×, −0.2% | 0.88×, −1.1% | 0.89×, −0.4% | 0.92×, −0.6% |
| 10 | 0.94×, 0.0% | 0.92×, 0.0% | 0.91×, 0.0% | 0.90×, 0.0% | 0.89×, 0.0% | 0.91×, 0.0% |
| 11 | 0.96×, 0.0% | 0.93×, 0.0% | 0.93×, 0.0% | 0.87×, 0.0% | 0.86×, 0.0% | 0.90×, 0.0% |
| 12 | 0.93×, 0.0% | 0.90×, 0.0% | 0.91×, 0.0% | 0.82×, 0.0% | 0.80×, 0.0% | 0.84×, 0.0% |

### Whole files

[`examples/bgzf.rs`](examples/bgzf.rs) of zflate 1.1.0, whose decompression was slower than now, against
`bgzip -@` of htslib 1.24, which uses libdeflate: seconds for a BAM of 789 MB uncompressed (ONT) and one of 417 MB (HiFi), read from memory and
written to `/dev/null`.

| | Threads | ONT: zflate | bgzip | HiFi: zflate | bgzip |
|---|---:|---:|---:|---:|---:|
| Decompression | 1 | **0.83** | 1.09 | **0.38** | 0.50 |
| | 8 | **0.13** | 0.16 | **0.060** | 0.076 |
| | 16 | **0.10** | 0.13 | **0.048** | 0.062 |
| Compression, level 1 | 1 | **1.26** | 3.39 | **0.63** | 1.57 |
| | 8 | **0.22** | 0.52 | **0.11** | 0.25 |
| | 16 | **0.18** | 0.42 | **0.09** | 0.20 |

The level 1 files were 8% (ONT) and 10% (HiFi) smaller than bgzip's. A disk slower than the
decompression makes both take as long as the disk does.

### Other CPUs

- On an AMD CPU, a tester reports an earlier zflate's level 1 at about 3 times the speed of libdeflate on
  two PacBio and Nanopore BAMs, with output about 3% smaller, and decompression at about 1.4
  times. The version of libdeflate was not reported.
- On another Intel CPU and an Apple one, see [`docs/BENCHMARKS.md`](docs/BENCHMARKS.md), which has every
  file and level, including where zflate is slower. Most of it is older than the branch-free decoder and
  the new levels 1 to 9, and against older versions of libdeflate.
- [`docs/PERFORMANCE-LOG.md`](docs/PERFORMANCE-LOG.md) records how everything was measured, and
  every change tried on the way.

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
zflate = { version = "1.1", default-features = false }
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
