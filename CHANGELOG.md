# Changelog

## [Unreleased]

- Decompression on x86-64 CPUs with AVX2 and BMI2 is faster on data that compresses little, most of all
  on long-read BAM written at level 1: 1.35 times as fast as 1.1.0 on Nanopore reads and 1.4 times on
  HiFi reads. On long-read BAM written by htslib it is 1.04 to 1.05 times as fast. The decoder's tables
  are now built with vectors, and blocks that are nearly all literals have a loop of their own. A
  `Decompressor` takes about 50 KB more memory there.
