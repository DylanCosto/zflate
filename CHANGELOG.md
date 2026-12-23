# Changelog

## [Unreleased]

## [1.2.0] - 2026-12-23

- Decompression on x86-64 CPUs with AVX2 and BMI2 is faster on data that compresses little, most of all
  on long-read BAM written at level 1: 1.35 times as fast as 1.1.0 on Nanopore reads and 1.4 times on
  HiFi reads. On long-read BAM written by htslib it is 1.04 to 1.05 times as fast. The decoder's tables
  are now built with vectors, and blocks that are nearly all literals have a loop of their own. A
  `Decompressor` takes about 50 KB more memory there.
- An output buffer larger than the decompressed data no longer slows decompression down. The decoder was
  chosen by the buffer's size alone. With a buffer far too large, BAM is now decompressed 1.2 to 1.6
  times as fast, and VCF of one sample 1.9 times.
- Level 1 has a parser of its own for BCF and VCF, or text with as many separators, on x86-64 CPUs with
  AVX2 and for inputs up to 65,535 bytes. Against 1.1.0's level 1:
  - Files of one sample are 1.6 to 1.8 times as fast, and 5% (BCF) and 17% (VCF) smaller.
  - Of a large cohort, BCF is 1.2 times as fast and 0.6% larger, and VCF 1.4 times and 6% smaller.
  - A program's source is 1.4 times as fast and 1% larger. FASTQ of Illumina reads is 1.6 times as fast
    and 4% smaller.

  Reads in BAM are compressed as before, to the same bytes.
- Levels 2 to 9 write smaller long-read BAM on x86-64 CPUs with AVX2, for inputs up to 65,535 bytes,
  such as BGZF blocks. Each 2 KiB of a block is written with matches or as literals alone, whichever is
  smaller, as level 1 does, and at levels 2 and 3 what looks better as literals is not searched. Against
  1.1.0's same levels:
  - Levels 2 and 3 are 1.6 to 1.7 times as fast on Nanopore and HiFi reads. On HiFi reads they are 9% to
    10% smaller, on Nanopore reads 0.1% to 0.5%.
  - Levels 4 to 9 are 3% to 4% smaller on Nanopore reads and 8% to 9% smaller on HiFi reads. Level 4 is
    1.15 to 1.25 times as fast, and the others are from 4% slower to 1.16 times as fast.
  - Level 6 does not look for 3-byte matches. It is 1.1 to 1.3 times as fast on Illumina BAM, BCF, VCF
    and program text, at -0.8% to +0.4% in size.
  - Levels 7 to 9 are 0.2% to 1.1% smaller on those, and 2% to 7% slower. FASTA is 1.4% to 1.6% larger.

  The compressed bytes of these levels now depend on the CPU, as level 1's do. A compressor takes about
  0.6 MB more memory there.
- Levels 10 to 12 are faster on x86-64 CPUs with AVX2, with the same output: level 10 1.05 to 1.2 times,
  and level 12 1.14 to 1.58 times. The search for the cheapest path takes eight match lengths at a time.
- Level 2 parses lazily, without 3-byte matches, as levels 3 to 5 do. On Illumina BAM, BCF, VCF and
  program text it is 1.07 to 1.24 times as fast as it was, and 1.6% to 8.2% smaller. A list of random
  words came out 3.5% larger.
- Levels 3 and 4 parse lazily, without 3-byte matches, as level 5 does. Level 4 was slower than level 5,
  with larger output on all but BCF. Their compressed bytes change: on BAM they are 0.4% to 1.3% smaller
  and 1.1 to 1.2 times as fast, on BCF and VCF 1.3 to 1.4 times as fast, at -7.7% to +3.3% in size. DNA
  as text, such as FASTA, pays for it: up to 6.9% larger, at up to twice the speed.
