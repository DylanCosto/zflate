# Changelog

## [Unreleased]

- Decompression on x86-64 CPUs with AVX2 and BMI2 is faster on data that compresses little, most of all
  on long-read BAM written at level 1: 1.35 times as fast as 1.1.0 on Nanopore reads and 1.4 times on
  HiFi reads. On long-read BAM written by htslib it is 1.04 to 1.05 times as fast. The decoder's tables
  are now built with vectors, and blocks that are nearly all literals have a loop of their own. A
  `Decompressor` takes about 50 KB more memory there.
- Levels 3 and 4 parse lazily, without 3-byte matches, as level 5 does. Level 4 was slower than level 5,
  with larger output on all but BCF. Their compressed bytes change: on BAM they are 0.4% to 1.3% smaller
  and 1.1 to 1.2 times as fast, on BCF and VCF 1.3 to 1.4 times as fast, at -7.7% to +3.3% in size. DNA
  as text, such as FASTA, pays for it: up to 6.9% larger, at up to twice the speed.
