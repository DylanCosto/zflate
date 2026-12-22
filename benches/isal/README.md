# zflate against ISA-L

Compares the fast parser (`Compressor::try_new_fast`, and level 1 on a CPU with AVX2) and the
level 1 of other CPUs with ISA-L's level 1, block by block, on BGZF files (BAM, BCF, bgzipped
text). It is a project of its own, so that zflate does not depend on ISA-L, and is not in the
published crate.

ISA-L picks its code by the CPU, and has AVX-512 code that zflate has not. A result from a CPU
with AVX2 only says nothing about one with AVX-512: run it there. The first line printed says
which the CPU has.

It needs Linux, Rust 1.91 or later, a C compiler, and ISA-L with its headers: from the system
(`apt install libisal-dev`), or the version the results in this repository are for, from
conda-forge:

```bash
conda create -y -p ./isal -c conda-forge isa-l=2.32.1
```

Then, with an idle core's number and some BAMs (long reads are what the level is tuned for):

```bash
ISAL_PREFIX=$PWD/isal benches/isal/run.sh 8 -n 20 hifi.bam ont.bam
```

Without `ISAL_PREFIX` it uses the system's ISA-L. The options: `-n` processes a file (10), `-r`
timings in each, of which the best counts (5), `-m` compressed megabytes from the middle of each
file (8), `-c` the compressors, compared with the first (`isal1,fast,ordinary`; also `isal0` to
`isal3`, `zflate0` to `zflate12` and `libdeflate0` to `libdeflate12`). `FILE@0.2` takes the
megabytes from around 20% of the file.

It prints the median over the processes of the speed relative to the first compressor, with the
range and the standard deviation: a lead smaller than those is noise. Every output is decoded
with libdeflate and compared before anything is timed; a wrong one stops the run.
