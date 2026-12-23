# Benchmarks

## zflate 1.2.0 against other codecs, x86-64 with AVX2

Measured on an Intel CPU with AVX2 and without AVX-512, on public files: Nanopore (ONT), PacBio HiFi and
Illumina BAMs, a BCF and a bgzipped VCF of one sample, and a BCF and a bgzipped VCF of the 1000 Genomes
Project's many samples. The others are libdeflate 1.27.1, ISA-L 2.32.1, zlib-ng 2.3.3 and zlib-rs 0.6.10.
The figures are from shortly before 1.2.0: a later change to how the decoder is chosen costs BCF and the
VCF of a cohort up to 3% at decompression.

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

### Other CPUs

- On an AMD CPU, a tester reports an earlier zflate's level 1 at about 3 times the speed of libdeflate on
  two PacBio and Nanopore BAMs, with output about 3% smaller, and decompression at about 1.4
  times. The version of libdeflate was not reported.
- The rest of this page is from another Intel CPU and an Apple one. Most of it is older than the
  branch-free decoder and the new levels 1 to 9, and against older versions of libdeflate.

## Earlier versions, against libdeflate 1.26

zflate against libdeflate 1.26, one core, on the BGZF blocks of public files: GIAB samples
(Illumina, PacBio HiFi and ONT BAMs), 1000 Genomes, cohort BCFs, and non-human genomes. Each
percentage is zflate's speed (or size) as a share of libdeflate's on the same blocks, in the
same process. [`PERFORMANCE-LOG.md`](PERFORMANCE-LOG.md) describes the files
and the methods (§2), and every change that was measured on the way here, including those
that did not work. A wider comparison, against other codecs on long-read BAM and CRAM, is in
[`LONG-READ-CODECS.md`](LONG-READ-CODECS.md). Commit hashes in these documents refer to zflate's development history before its public release; the public repository starts from that code as one commit.

The machines:

- **x86-64**: Intel Xeon Gold 5418Y (Sapphire Rapids, AVX-512, BMI2), a shared virtual
  machine; every run is pinned to an idle core.
- **Arm**: Apple M4 Pro.

Code layout alone moves a single build's results by 1–4%, so the main tables are the mean of
three builds with loops aligned to 16, 32 and 64 bytes ("layout-robust"); single-build
tables say so. The raw outputs of the 2026-11-07 compression runs are in
[`results/`](results/).

The code for `cargo bench` (criterion) is in [`../benches/`](../benches/); the comparisons
here come from `examples/profile.rs` (decompression), `examples/compress.rs` (compression),
`examples/validate.rs` (whole files) and `benches/arm-check.sh` (Apple silicon). All of them
take BGZF files as arguments, or from `ZFLATE_CORPUS`.

## Decompression

The x86-64 figures here are the ordinary decoder's, from before the branch-free one became the
default. That one's are in the performance log (§5.18): on the same Xeon, 107–140% of the
ordinary decoder's speed on the eight BAM, BCF and VCF windows compared there.

### x86-64, every corpus file

Layout-robust, 48 MB windows of whole blocks (from the performance log, §3.1). A later
change moved the BMI2 decoder loop out of line; nine of these files measured after it are
within 1.2 points of these figures (§5.13).

| File | Set | libdeflate GiB/s | zflate GiB/s | zflate / libdeflate |
|---|---|---:|---:|---:|
| GIAB HG001 ONT, window at 30% | long read, tuning | 0.372 | 0.396 | 106.5% |
| GIAB HG002 HiFi chr20 | long read, tuning | 0.757 | 0.811 | 107.2% |
| Arabidopsis HiFi (minimap2) | long read, tuning | 0.647 | 0.809 | 125.1% |
| GIAB HG001 ONT, window at 70% | long read, held out | 0.374 | 0.400 | 106.8% |
| GIAB HG002 HiFi whole genome, window at 25% | long read, held out | 0.890 | 0.960 | 107.9% |
| fly HiFi | long read, held out | 0.402 | 0.456 | 113.5% |
| fly dense reads | long read, held out | 0.403 | 0.455 | 112.8% |
| Arabidopsis HiFi, a second alignment | long read, held out | 0.648 | 0.814 | 125.6% |
| fly reads vs. targets | long read, held out | 0.370 | 0.419 | 113.2% |
| `x.bam` | BAM, tuning | 2.862 | 3.010 | 105.2% |
| GIAB Illumina chr20 | BAM, tuning | 0.802 | 0.864 | 107.7% |
| GIAB HG001 ONT, window at 50% | BAM, held out | 0.400 | 0.426 | 106.5% |
| Illumina, rewritten | BAM, held out | 0.786 | 0.843 | 107.3% |
| `short.name.bam` | BAM, held out | 3.204 | 3.480 | 108.6% |
| `c3.bcf` | BCF, tuning | 3.195 | 3.595 | 112.5% |
| cohort `x.bcf` | BCF, tuning | 2.585 | 3.193 | 123.5% |
| `hi.bcf` | BCF, tuning | 3.175 | 3.564 | 112.3% |
| cohort `la.bcf` | BCF, held out | 2.590 | 3.189 | 123.1% |
| cohort `sorted.bcf` | BCF, held out | 2.595 | 3.200 | 123.3% |
| `sa.bcf` | BCF, held out | 2.896 | 3.081 | 106.4% |
| `lo.bcf` | BCF, held out | 3.116 | 3.500 | 112.3% |
| `c4.bcf` | BCF, held out | 3.156 | 3.539 | 112.2% |
| 1000 Genomes chr22 VCF | VCF | 1.636 | 2.780 | 169.9% |
| cohort `x.vcf.gz` | VCF | 1.344 | 2.571 | 191.4% |

Over each set (time-weighted): long reads 111.3% tuning, 112.6% held out; BAM 107.1% and
112.0%; BCF 116.4% and 115.5%; VCF 181.1%. A bgzipped FASTA: 120.8%.

### x86-64, with the CRC32 check

Decompression followed by the block's CRC32, each library with its own (one build, best of 3):

| File | libdeflate GiB/s | zflate GiB/s | zflate / libdeflate |
|---|---:|---:|---:|
| GIAB HG001 ONT | 0.369 | 0.391 | 106.0% |
| GIAB HG002 HiFi chr20 | 0.747 | 0.791 | 105.9% |
| Arabidopsis HiFi | 0.640 | 0.788 | 123.1% |
| `x.bam` | 2.709 | 2.845 | 105.0% |
| GIAB Illumina chr20 | 0.791 | 0.843 | 106.6% |
| `c3.bcf` | 2.982 | 3.228 | 108.2% |
| cohort `x.bcf` | 2.459 | 2.954 | 120.1% |
| 1000 Genomes chr22 VCF | 1.571 | 2.601 | 165.6% |

### Whole files

Every block of each file decoded and checked against its CRC32 and length, then timed per
core with the CRC32 check, four workers at once (`examples/validate.rs`). Over the eleven
BAMs and two CRAMs checked (§3.3 lists them all), every one of the 16,420,083 BGZF blocks
and 682,890 CRAM gzip blocks was correct.

| File | Blocks | Compressed → inflated | zflate / libdeflate |
|---|---:|---|---:|
| GIAB Illumina HG003 NovaSeq 35×, whole genome | 4,852,927 | 46.80 → 315.83 GB | 104.4% |
| GIAB HG002 PacBio HiFi, whole genome | 5,351,415 | 67.27 → 267.52 GB | 113.1% |
| GIAB HG001 ONT, whole genome | 5,097,827 | 115.57 → 254.64 GB | 105.7% |
| GIAB HG002 PacBio HiFi chr20 | 120,041 | 1.52 → 6.00 GB | 112.6% |
| Arabidopsis HiFi, two alignments | 146,559 / 149,839 | 1.63 → 7.61 / 1.68 → 7.82 GB | 121.2% / 120.3% |
| CRAM 3.1, Illumina chr20: its gzip blocks | 19,246 | 0.06 → 0.30 GB | 119.2% |
| CRAM 3.0, ONT HG003, whole genome: its gzip blocks | 663,644 | 2.47 → 9.74 GB | 123.5% |

### Apple M4 Pro

Long-read BAMs, one block per call and through `deflate_decompress_batch`, which decodes two
blocks at a time on Arm (with the CRC32 check; §5.13):

| File | One block | Batch |
|---|---:|---:|
| HiFi, tuning (2 windows) | 119.6% | 143.1–143.3% |
| HiFi, held out (3 windows) | 118.3–119.4% | 141.8–144.9% |
| ONT, tuning (2 windows) | 114.7–118.8% | 145.0–150.3% |
| ONT, held out | 114.8% | 144.5% |
| HiFi, highly compressible (12:1) | 105.0% | 105.0% |

On a HiFi BAM, an ONT BAM and an annotated VCF, one block per call with the CRC32 check:
123.2%, 119.8% and 112.9% (§5.14).

## Compression

### Levels 1 and 5, x86-64

Layout-robust, 4 MiB windows; the size is zflate's output as a share of libdeflate's
([raw](results/x86-levels-1-and-5.txt)).

| File | Level 1 speed | Level 1 size | Level 5 speed | Level 5 size |
|---|---:|---:|---:|---:|
| GIAB Illumina chr20 BAM | 95.8% | 99.91% | 125.1% | 100.75% |
| `x.bam` | 92.2% | 99.97% | 155.6% | 99.54% |
| GIAB HG002 HiFi chr20 BAM | 100.6% | 99.97% | 124.5% | 101.12% |
| GIAB HG001 ONT BAM | 115.8% | 99.97% | 121.6% | 99.90% |
| Arabidopsis HiFi BAM | 117.6% | 100.00% | 126.7% | 100.11% |
| cohort `x.bcf` | 231.9% | 99.97% | 168.8% | 99.83% |
| `c3.bcf` | 224.2% | 99.97% | 165.1% | 101.43% |
| 1000 Genomes chr22 VCF | 142.1% | 99.97% | 171.9% | 99.11% |
| `idx.vcf.gz` | 143.4% | 99.96% | 176.5% | 101.41% |
| bgzipped FASTA | 88.7% | 99.97% | 134.8% | 99.01% |
| annotation TSV | 89.3% | 99.97% | 122.5% | 101.14% |

### Every level, x86-64

One build, 4 MiB windows ([raw](results/x86-every-level.txt)). Speed:

| Level | Illumina BAM | HiFi BAM | ONT BAM | BCF | VCF | FASTA |
|---|---:|---:|---:|---:|---:|---:|
| 0 | 116% | 113% | 100% | 102% | 101% | 105% |
| 1 | 96% | 101% | 115% | 231% | 141% | 88% |
| 2 | 102% | 104% | 101% | 109% | 109% | 99% |
| 3 | 100% | 101% | 100% | 108% | 108% | 98% |
| 4 | 98% | 99% | 98% | 105% | 106% | 96% |
| 5 | 125% | 124% | 121% | 167% | 171% | 134% |
| 6 | 98% | 98% | 100% | 103% | 102% | 100% |
| 7 | 97% | 96% | 98% | 100% | 100% | 98% |
| 8 | 94% | 93% | 94% | 96% | 97% | 95% |
| 9 | 93% | 92% | 93% | 94% | 96% | 94% |
| 10 | 110% | 101% | 102% | 97% | 100% | 89% |
| 11 | 117% | 105% | 108% | 99% | 102% | 89% |
| 12 | 120% | 106% | 112% | 101% | 105% | 89% |

Size, the difference from libdeflate's output:

| Level | Illumina BAM | HiFi BAM | ONT BAM | BCF | VCF | FASTA |
|---|---:|---:|---:|---:|---:|---:|
| 0 | 0 | 0 | 0 | 0 | 0 | 0 |
| 1 | −0.09% | −0.03% | −0.03% | −0.03% | −0.03% | −0.03% |
| 2–4 | 0.00% | 0.00% | 0.00% | −0.02 to −0.03% | −0.03 to −0.04% | 0.00% |
| 5 | +0.75% | +1.12% | −0.11% | −0.17% | −0.89% | −0.99% |
| 6–12 | 0.00% | 0.00% | 0.00 to +0.01% | −0.02 to −0.03% | −0.03 to −0.04% | 0.00% |

Level 5 is tuned for speed: it searches less deeply than libdeflate's and takes no 3-byte
matches. The other levels follow libdeflate's parameters.

### Apple M4 Pro

`benches/arm-check.sh`, 4 MiB windows (§5.14):

| | HiFi BAM | ONT BAM | VCF |
|---|---:|---:|---:|
| Level 1 | 107.0% | 121.1% | 99.4% |
| Level 1 size | 99.98% | 99.96% | 99.93% |
| Level 5 | 144.7% | 133.8% | 134.9% |
| Level 6 | 118.5% | 111.2% | 115.5% |

## CRC32

x86-64 (VPCLMULQDQ with AVX-512), GiB/s:

| Bytes | libdeflate | zflate | crc32fast |
|---:|---:|---:|---:|
| 16 | 3.7 | 3.8–4.0 | 2.7 |
| 64 | 12.2 | 10.4 | 7.6 |
| 256 | 34.1 | 33.1 | 20.1 |
| 1 KiB | 58.4 | 55.8 | 32.7 |
| 4 KiB | 71.2 | 70.2 | 55.1 |
| 64 KiB | 66.1 | 66.1 | 60.4 |
| 1 MiB | 76.6 | 66.7 | 60.7 |

Apple M4 Pro (PMULL with EOR3, and the CRC instructions at once), GiB/s: 91.1 against
libdeflate's 78.0 at 64 KiB, 71.3 against 62.5 at 4 KiB, and 21.4 against 24.0 at 64 bytes.

## Long-read codecs, x86-64

[Long-read codec comparison: level 5, x86](LONG-READ-CODECS.md) records the
2026-11-07 comparison across C and Rust codecs on ONT and HiFi BAM, CRAM 3.0 and
CRAM 3.1, including comparable-size settings and shared-input decoding. It includes
raw measurements, correctness exclusions and the limits of the comparison.
This is a separate single-build experiment from the layout-robust results above.
