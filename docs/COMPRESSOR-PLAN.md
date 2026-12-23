# Compressor plan

zflate gets a DEFLATE compressor (raw, zlib, gzip) to replace libdeflate's in pasta. The output
need not match libdeflate's byte for byte. It must decompress to the input, with every
decoder, at every level, and be about as small as libdeflate's.

## What pasta needs

- BGZF blocks of at most 65,280 bytes, at libdeflate levels 0–12. HTSlib-style levels 1–9 map
  to libdeflate's {1, 2, 3, 5, 6, 7, 8, 10, 12}, so BAM and BCF are written at 7 by default,
  sort's temporary files at 1, and `CompressionLevel::default()` is 6.
- CRAM gzip blocks: gzip at levels 0–9, any size (often far larger than 64 KiB).
- A bound to size the output buffer. Data that does not compress must still fit in it, since
  the BGZF writer has no fallback with libdeflate: output is never larger than stored blocks.

## Design

libdeflate's, ported: its algorithms are well tuned, and matching its ratio is the bar.

| Levels | Match finder | Parser | Blocks |
|---|---|---|---|
| 0 | none | stored | 65,535-byte stored blocks |
| 1 | hash table, 2 entries a bucket | greedy, nice length 32 | at most 65,535 bytes or 8,192 sequences |
| 2 | hash chains (3- and 4-byte hashes) | greedy | split by statistics, at most 300,000 bytes |
| 3–5 | hash chains (4-byte hashes) | lazy (one step) | as 2 |
| 6–7 | hash chains (3- and 4-byte hashes) | lazy (one step) | as 2 |
| 8–9 | hash chains (3- and 4-byte hashes) | lazy (two steps) | as 2 |
| 10–12 | binary trees | near-optimal, iterated costs | as 2 |

Shared by all levels:
- length-limited canonical Huffman codes (litlen 14 bits, offset 15, precode 7)
- the choice of the cheapest of dynamic, static and stored for each block, from its exact
  cost in bits; the cost also proves the block fits before it is written
- the block-split heuristic (literal and match statistics, checked every 512 observations)
- the minimum match length chosen from the literals' spread

Positions in the match finders are `i16` relative to a base that slides every 32 KiB, as in
libdeflate, so the tables stay small: 256 KiB for hash chains, 128 KiB for the hash table.
(Later, inputs up to 64 KiB kept absolute positions, and level 1's table for them grew to
512 KiB: see "Level 1, and inserts that cannot matter".)

Rust shape:
- `Compressor::new(CompressionLevel)`; `deflate_compress`, `zlib_compress`,
  `gzip_compress` into a caller's buffer, returning the length or
  `CompressionError::InsufficientSpace`; `*_compress_bound` functions
- the state per level is an enum of boxed match finders, allocated once and reused
- safe code first; `unsafe` only where a measurement shows it pays, each with its proof,
  as in the decoder

## Correctness

- unit tests for the Huffman builder (Kraft sum, length limit, canonical order), the precode
  and the slot tables
- round trips at every level through zflate, libdeflate and zlib: corpus blocks, and made-up
  inputs (empty, 1 byte, zeros, random, short and long periods, offsets at 32,768, inputs past
  32 KiB and 300 KiB, for the window slide and block splits)
- output never larger than the bound; too-small buffers give `InsufficientSpace`, never a
  short or broken stream
- Miri on small inputs, and the guard-page test, once there is `unsafe`

## Targets, per level, on the corpus

- size within 0.5% of libdeflate's
- speed at least libdeflate's, then better

## Stages

1. Levels 0–9, with tests and the comparison tool.
2. Levels 10–12.
3. Speed: profile against libdeflate.
4. pasta: compression through zflate with the `zflate` feature; tests; end-to-end timings.

## Status

Stages 1 and 2 are done: all 13 levels, raw DEFLATE, zlib and gzip. Output is 0.03–0.05%
smaller than libdeflate's at levels 1–12 on the test inputs (the first position is hashed
properly; libdeflate hashes it as 0), and identical in size at level 0.

Tests: round trips through zflate, libdeflate and zlib at every level and format; the bound;
`InsufficientSpace` one byte short, and output independent of the room given; the exact
block cost checked against the bits written (debug assertions); guard pages around inputs
and outputs; Miri on a zflate-only round trip.

### Speed experiments, levels 1–9

Each row is the zflate / libdeflate speed ratio on `ilmn.chr20.bam` and `x.bcf` (4 MB
windows), from the layout-robust method once it was adopted: the mean of three builds with
loops aligned to 16, 32 and 64 bytes (each build agreed within about 1%).

| Change | Effect |
|---|---|
| The safe port | 84–90% |
| Unchecked loads of chain candidates (clamped below `pos`) | +0–2 |
| Prefetching the next position's hash buckets, as libdeflate does | ±1 |
| Bit writer's slow path given values, so its state stays in registers | 0 |
| Sequences in a fixed slice, the counts in a local (no `Vec::push`) | +2 at level 1, 0 elsewhere |
| Each parser in its own function | 0 |
| Hash-chain tables in one allocation | −9 at levels 6–7: the link lookup took 4 instructions, not 2 |
| … with the links at offset 0 | back to 86–88% |
| A never-taken branch instead of the clamp | 0 |
| `-C target-cpu=native` (not kept) | 0 to −5 |
| `lz_extend` comparing 4 words unrolled, `cold_path` on libdeflate's unlikely branches | +3–5: 88–90% |
| Unchecked `lz_extend` for candidates (reverted) | −1 |
| Offset slot stored in the sequence, length tables padded, literal tail unrolled | ±2 |
| Block state as two pointers and a fixed-size array | ±1 |

The profile is flat (no source line above 7%), and both compressors spend the same share in
match finding and block writing, each about 10% slower in zflate. The loops spill to the
stack where libdeflate's do not, and changes that only move register allocation swing the
result by ±2–9%. The likely remaining gap is code generation: libdeflate here is built by
GCC 15, zflate by LLVM. Not tested: there is no clang on the machine to build libdeflate
with LLVM too.

### The VCF size bug

The minimum-match-length table (`choose_min_match_len`) was copied from libdeflate by hand
with two entries missing, so data with 43–44 distinct byte values got a minimum of 4
instead of 5: VCF output was 0.2–7% larger than libdeflate's at levels 4–9. The table is
now generated from libdeflate's source, and `sizes_track_libdeflate` checks each input
within 1%, not only the total, which had hidden it.

### Level 5

Level 5 is the target: libdeflate's level 5 keeps most of level 7's
ratio at about twice its speed. The goal: the same size, faster.

What does not work, measured against libdeflate level 5 on `ilmn.chr20.bam`,
`hifi.chr20.bam`, `x.bcf` and the 1000 Genomes chr22 VCF:

- **Other parameters.** A sweep of 79 combinations of parser (greedy, lazy, lazy2), depth
  and nice length found none as small as libdeflate's level 5 and faster: its settings
  are on the frontier. Even depth 2 is only ~1.2× faster, at +4–14% size, so most of level
  5's time is per position, not deep chain walks.
- **ISA-L** (igzip 2.31) is 1.6–5× faster but 12–30% larger than libdeflate level 5, larger
  even than libdeflate level 1.
- **A row match finder** (zstd's design: 32 recent positions and 8-bit tags a bucket):
  slower at levels 2–6 (inserting into 640 KB of tables) and larger at 6–9.
- **Paired chain walks** (two positions' chains interleaved): slower at level 5.
- **Inserting only part of each long match**: up to 1.6× faster on BCF, but +0.3–2% size.
  (A cap on every match; leaving out only the inserts no search can reach, in periodic
  matches, keeps the output identical: see "Level 1, and inserts that cannot matter".)
- Deferring the 3-byte candidate's load; huge pages for the tables; a BMI2 or native build;
  keeping the 3-byte heads only while the minimum match is 3 or 4 (VCF +7 points, but HiFi
  and BCF switch often and lose 4–8); smaller hash tables (VCF and BCF +2–3, BAM −2).

What works, all with identical output:

| Change | Effect (speed vs libdeflate level 5) |
|---|---|
| Start | 88–90% |
| Panic-free literal reads (`get(..).unwrap_or`) and a returning, not panicking, search guard | +2–9 points |
| Unchecked loads in the chain search and insertion, each proven by one check | +1–2 |
| Rebase with a saturating add (`paddsw`), as libdeflate's SSE2 version | +1 |
| Codeword reversal by byte table; a plain loop for precode runs | +1 |
| The block body written through a local `BitWriter` (kept in registers) | +0–0.5 |
| Inputs up to 64 KiB (BGZF's) keep absolute 16-bit positions: no window moves, no per-position window test, and one unsigned compare checks a candidate is in the window and before `pos` (replacing the cutoff test and the soundness guard) | +2–7 |
| Flush after a run's last literals only when there are some (runs between matches are often empty) | +0.2–0.6 |
| Codeword and length packed in one table entry for the writer | 0 (kept: simpler) |
| Block-split observations derived from the symbol counts at each check, not counted per symbol in memory (the same decisions) | +2–4 |
| Now | BAM 100.5–100.6%, BCF 105.6%, VCF 106.4% |

Also tried in this round, and reverted:

- Multi-hop chain links (libdeflate's PR 465, after 1.26: four next positions per link
  entry, a load every fourth step). As `[i16; 4]`, BCF fell to 45%: inserting a position
  in a run reads the entry the last insertion wrote, and four 2-byte stores do not forward
  to an 8-byte load. As `u64`, BCF 75%, BAM +1.5. With the run's link kept in a register,
  every file was slower (88–96%): the 256 KiB link table and the extra insertion work cost
  more than the shorter waits save here.
- Two tables of symbol counts, alternating, so that repeated symbols do not chain their
  increments (zstd's `HIST_count_parallel`): 1–1.5 points slower.

A survey of other compressors (zlib-ng, Chromium and Cloudflare zlib, AMD AOCL, Intel IPP,
zlib-rs, miniz_oxide, ISA-L, slz) found no published measurement of any beating libdeflate
at levels 5–6, per core, at equal size.

The lesson of the biggest one: a possible panic in a hot loop costs more than its compare;
it constrains the whole loop's code. Removing the remaining bounds checks altogether, as
an experiment, was worth 6–9 points, of which these changes recovered most.

The two guards left in the search (a candidate must be before `pos`; the search's bytes
must be in the input) cost 1.3–2.6 points. They are redundant with the tables' invariants,
but they make the unchecked loads sound whatever the tables hold. Without them: 95.6–99.2%.

### Level 5 trades a little size for speed

Level 5 may be up to 1–2% larger than libdeflate's for speed. libdeflate's level 5
searches 16 positions deep and its look-ahead 8, and stops at 30 bytes; zflate's searches 12
deep, its look-ahead 3, and stops at 48. Chosen from sweeps of depth, look-ahead depth and
nice length (look-ahead depth is the strongest lever, and libdeflate fixes it at half),
keeping every file within 1.5%.

### Level 5 takes no 3-byte matches

libdeflate allows 3-byte matches (within 8 KiB) when a block's first 4 KiB uses 80 or more
distinct byte values, which binary BAM and BCF data always do. There they cost more than
they save: with a minimum of 4, output at level 5 is 0.4% smaller on both ONT BAMs, 0.5%
on `x.bcf`, 0.1% on `c3.bcf`, and 0.15% and 0.08% larger on HiFi and Illumina BAMs. VCF,
TSV and FASTA already get a minimum of 4 or more. (A minimum of 5 is mixed: −1.9% on
`minimap2.bam`, but +1.8% on Illumina and +0.9% on HiFi.)

Without 3-byte matches, level 5 keeps no 3-byte hash table: no hash, head load and store at
every position, and a 64 KiB smaller table to clear for each input. That alone took the
speed from 107.6% to 120.9% on ONT, 113.2% to 121.1% on HiFi and 117% to 136% on BCF, at
the same search settings; VCF went from 119% to 137% with identical output.
Levels 2 and 6–9 keep libdeflate's minimum. (So did 3 and 4, until "Levels 3 and 4 parse
lazily too".)

With libdeflate's own level 5 settings (16, 8, 30), this alone is 109–129% of libdeflate's
speed and within +0.14% of its size on every file (smaller on most); with (16, 8, 65),
smaller on every file at 106–123%.

Mean of three builds, against libdeflate 1.26 level 5:

| File | Speed | Size | Before this round |
|---|---|---|---|
| HiFi BAM (`hifi.chr20.bam`) | 123.7% | +1.12% | 114.0%, +0.79% |
| ONT BAM (HG001 PAW79146) | 123.0% | −0.11% | 108.0%, +0.24% |
| ONT BAM (`minimap2.bam`) | 126.4% | +0.11% | 112.5%, +0.40% |
| Illumina BAM (`ilmn.chr20.bam`) | 125.4% | +0.75% | 110.8%, +0.49% |
| BCF (`x.bcf`, `c3.bcf`) | 139.5%, 139.3% | −0.17%, +1.43% | 117.8%, 115.2% |
| VCF (1000 Genomes chr22, `idx.vcf.gz`) | 140.6%, 141.5% | −0.89%, +1.41% | 119.2%, 117.8% |
| Annotation TSV (`annot.tsv.gz`) | 122.2% | +1.14% | 115.6% |
| FASTA (`fragmented-reference.fa.gz`) | 133.9% | −0.99% | 129.4% |

The three builds agree within 1%, but for FASTA (129–138%). "Before this round": depth 12,
look-ahead 4, with 3-byte matches.

Tried in this round, and not kept:

- **Ending the look-ahead early.** Taking a match of 16, 24 or 32 bytes or more without
  looking ahead, or looking ahead less deeply after an 8-, 12- or 16-byte match (zlib's
  `max_lazy` and `good_match`), trades size for speed along the same curve as the depth
  settings: no better.
- **Counting symbols out of the search loop**, from the sequences, at each block-split check
  and at the block's end (identical output): 7% slower. Each literal run's length is
  unpredictable, so the separate loop mispredicts once a sequence, where the search loop
  had paid for that branch already; counting in four tables in turn did not help.
- **The lazy parser's threshold** (how much better the later match must be): 1 to 4
  makes no difference.
- **The block-split cutoff.** Splitting more readily (150, not 200) makes long-read BAMs
  0.25–0.45% smaller, but FASTA 1.0%, `c3.bcf` 0.3% and `idx.vcf.gz` 0.2% larger;
  splitting less (300) makes FASTA 2.5%, `c3.bcf` 1.2% and `idx.vcf.gz` 0.5% smaller, but
  long-read BAMs 0.65–0.9% larger. The best split depends on the data; a split test that
  estimates the bits saved, rather than comparing distributions, might win on both.

### Level 1, and inserts that cannot matter

Level 1 was the one level slower than libdeflate on most data (84–97% on BAM, VCF, FASTA
and TSV), and it writes pasta's temporary files. Two changes:

- **Inputs up to 64 KiB** (BGZF blocks) get their own level-1 table: 2^16 buckets of two
  `u32` entries, each an absolute 16-bit position below a 16-bit tag. The bucket index and
  the tag are the two halves of the 4-byte sequence times an odd constant, which is
  invertible, so a matching tag means the four bytes are equal: no load to check them, and
  the extension starts at byte 4. Longer inputs keep libdeflate's sliding `i16` table, in
  the first 128 KiB of the same allocation. Output is 0.00–0.09% smaller than before.
- **Inserts no search can reach** are left out, at levels 1 and 5 (the levels with no
  3-byte table). Inside a match of offset `p`, the sequence at each position is the one at
  `p` before it. Level 1 keeps two entries a bucket: if a match's last `2p` positions
  (before the three whose 4 bytes run past it) are inserted, every bucket an earlier
  position would have reached gets at least two newer entries, so the table ends as it
  would have. Level 5 searches 12 entries deep: its last `12p` positions leave every chain
  an earlier position joins with 12 newer entries in front of it, so no search reaches
  past them. Only matches of 31 or more positions take this path. A build with it turned
  off gives byte-identical output at every level, on the corpus and 400 synthetic inputs.

Mean of three builds (loops aligned to 16, 32, 64; best of three runs each; the builds
agree within 3.6 points), against libdeflate 1.26:

| File | Level 1 before | Level 1 after | Level 5 before | Level 5 after |
|---|---:|---:|---:|---:|
| `x.bcf`, `c3.bcf` | 158.6%, 159.9% | 231.9%, 224.2% | 138.8%, 138.2% | 168.8%, 165.1% |
| 1000 Genomes chr22 VCF, `idx.vcf.gz` | 89.3%, 89.9% | 142.1%, 143.4% | 140.2%, 141.0% | 171.9%, 176.5% |
| ONT BAM (HG001), `minimap2.bam` | 87.7%, 96.9% | 115.8%, 117.6% | 122.0%, 125.8% | 121.6%, 126.7% |
| HiFi BAM (`hifi.chr20.bam`) | 93.4% | 100.6% | 122.8% | 124.5% |
| Illumina BAM (`ilmn.chr20.bam`), `x.bam` | 88.4%, 83.7% | 95.8%, 92.2% | 125.1%, 155.9% | 125.1%, 155.6% |
| FASTA (`fragmented-reference.fa.gz`) | 80.2% | 88.7% | 134.7% | 134.8% |
| Annotation TSV (`annot.tsv.gz`) | 85.9% | 89.3% | 121.7% | 122.5% |

Level 5's output is unchanged; the gain is on data with long periodic runs, such as
genotype columns. Level 1 is still slower than libdeflate on short-read BAM, FASTA and TSV.

In pasta (the same commit built with each zflate): `vtools view -Ob` of a 500-sample BCF
1.13× faster on one thread and 1.07× with 8, the same bytes; a single-sample VCF.gz and
`bgzip` unchanged; `ntools sort` that spills to disk 1.02–1.04×; `markdup` 1.00–1.01×.

The costs: the short table is 512 KiB, four times libdeflate's. Clearing it for each input
is about 3% of level 1's time on `ilmn.chr20.bam` (a `memset`), and it no longer fits in
the 128 KiB L1 cache of Apple silicon's performance cores, as libdeflate's does. On an M4
Pro it is still faster: level 1 went from 96–98% of libdeflate to 107% (HiFi BAM), 121%
(ONT BAM) and 99.4% (VCF), with smaller output (`PERFORMANCE-LOG.md` §5.14).

### An experimental level 1 for BAM (`fast-level1`)

ISA-L 2.32.1's level 1 is 1.9–2.1 times as fast as zflate's on BAM, with output 1–9% larger. The
feature `fast-level1` adds `Compressor::try_new_fast`, a greedy level 1 for inputs up to 65,535
bytes a call. It is tuned for long reads: on the eight BAMs below it is faster than ISA-L's, with
smaller output. Where a setting traded one kind of data for another, long reads decided. The
ordinary level 1 gives the same bytes as before, and compresses longer inputs for this one too,
and those that look like BCF or VCF (below).

**The comparison with ISA-L is for AVX2 only.** The i5-12600K has no AVX-512, which ISA-L has code
for and zflate has not, so on a Xeon such as Sapphire Rapids ISA-L may be ahead: that has not
been measured.
[`benches/isal`](../benches/isal/README.md) repeats the comparison on another machine.

**Results.** i5-12600K, one pinned P-core, each BGZF block compressed on its own, 8 MB from the
middle of each file. Each number is the median of 20 processes, or 40 for the ONT files and
`pb.safe`, each taking the best of 5 rounds; the range is over the processes. libdeflate decoded
every output, and the bytes were compared. No file is truly held out: the chr22 HiFi, chr20 ONT,
`pb.safe` and WhatsHap ONT files decided most settings, `ont.safe` the width of the hash, and the
others were in one or two of the comparisons. ISA-L's speeds are worked out from the ratios where
there were 20 processes. The desktop and a process monitor were running.

| Long reads | Level 1, MiB/s | ISA-L 1 | Fast | Fast / ISA-L (range) | Size | Fast / level 1 | Size |
|---|---:|---:|---:|---:|---:|---:|---:|
| HiFi, chr22 | 282 | 559 | 727 | 1.30× (1.27–1.34) | −13.7% | 2.6× | −11.4% |
| HiFi, Revio HG002 | 315 | 625 | 775 | 1.24× (1.21–1.26) | −13.4% | 2.5× | −11.2% |
| PacBio, binned qualities (`pb.safe`) | 364 | 762 | 813 | 1.07× (1.04–1.10) | −11.2% | 2.2× | −7.9% |
| … at 20% of the file, many `SA` tags | 344 | 668 | 749 | 1.12× (1.09–1.14) | −5.1% | 2.2× | 0.0% |
| ONT, chr20 | 263 | 517 | 689 | 1.33× (1.28–1.38) | −8.9% | 2.6× | −7.7% |
| ONT (WhatsHap) | 253 | 493 | 654 | 1.33× (1.27–1.37) | −9.2% | 2.6× | −7.9% |
| ONT with methylation, HG002 | 240 | 459 | 674 | 1.47× (1.43–1.53) | −8.0% | 2.8× | −6.2% |
| ONT, chrX and chrY | 242 | 480 | 649 | 1.35× (1.33–1.39) | −9.4% | 2.7× | −8.0% |
| ONT, binned qualities (`ont.safe`) | 470 | 912 | 967 | 1.06× (1.03–1.10) | −1.0% | 2.1× | **+5.9%** |

A separate run of `benches/isal` on the same machine (5 processes) agreed: 1.29× ISA-L on the
chr22 HiFi file and 1.32× on chr20 ONT, and 1.23–1.38× with output 9–14% smaller on windows from
four more places: HG002 and HG004 HiFi, HG003 ONT and phased ONT.

Nanopore reads with binned qualities (here eight values) are the exception on size: they compress
to a sixth, mostly by short matches, of which a table with half of the positions misses many.
With all positions in the table that file came out 3% smaller, but no faster than from ISA-L.
The +5.9% is for the 8 MB timed, from the middle of the file. Over the whole file (1.07 GB) the
output is 2.4% smaller than level 1's, at 2.15 times its speed (one run).

Against the levels in ordinary use (4 MB of each file, 5 processes):

| | Level 3 | Level 5 | Level 6 |
|---|---:|---:|---:|
| HiFi, chr22 | 4.5×, −4.4% | 4.5×, −2.6% | 6.6×, −2.1% |
| ONT, chr20 | 4.6×, −0.3% | 4.6×, +1.0% | 6.1×, +1.6% |
| PacBio, binned (`pb.safe`) | 3.5×, −1.7% | 3.6×, +0.4% | 5.4×, +0.7% |
| ONT, binned (`ont.safe`) | 3.4×, +12.1% | 3.4×, +15.8% | 4.9×, +18.4% |

Other data, which nothing was tuned for (10 processes, before BCF and VCF went to level 1):

| File | Level 1, MiB/s | ISA-L 1 | Fast | Fast / ISA-L | Size | Fast / level 1 | Size |
|---|---:|---:|---:|---:|---:|---:|---:|
| Illumina BAM, chr20 | 391 | 782 | 953 | 1.22× | +0.7% | 2.4× | +8.8% |
| Illumina BAM (WhatsHap) | 445 | 873 | 1010 | 1.16× | −0.5% | 2.3× | +8.5% |
| `giab.bcf` | 693 | 1493 | 1151 | 0.77× | +7.6% | 1.7× | +8.7% |
| `kg.bcf` | 1107 | 1824 | 1242 | 0.68× | −4.9% | 1.1× | +5.7% |
| `kg.vcf.gz` | 1325 | 2466 | 1339 | 0.54× | +1.8% | 1.0× | +13.8% |
| `single.vcf.gz` | 685 | 1868 | 1179 | 0.63× | +4.2% | 1.7× | −2.7% |
| FASTA (GRCh38) | 293 | 546 | 825 | 1.51× | −14.2% | 2.8× | −12.4% |
| FASTQ, HiFi | 318 | 611 | 752 | 1.23× | −15.2% | 2.4× | −12.0% |
| SAM text, HiFi | 312 | 601 | 744 | 1.24× | −14.7% | 2.4× | −11.7% |
| FASTQ, Illumina | 467 | 998 | 1044 | 1.05× | −9.9% | 2.2× | +1.0% |
| SAM text, Illumina | 419 | 917 | 1012 | 1.10× | −7.7% | 2.4× | +1.4% |

Without AVX2 (the portable code, on the same x86-64 CPU) it is 0.75–1.18 times as fast as level 1
on long-read BAMs, 0.79–0.87 on Illumina's and 0.35–0.62 on variants. A compressor takes about
1.6 MB, against 1.06 for level 1.

**BCF and VCF went to the ordinary level 1**, until they got a parser of their own
([below](#a-level-1-for-bcf-and-vcf)). On them the fast parser's output is up to 15% larger
than level 1's, and on large cohorts it is no faster. `variants.rs` looks at 256 pieces of 8 bytes,
evenly spaced, and gives the block to level 1 if they look like either format. The choice depends
on the block alone. It takes about 0.4–1.1% of the parser's time on BAM, where it mostly stops
early, and 2–3.5% on variants.

The sample must come first. A block of a cohort's VCF takes level 1 roughly 220,000 cycles, and
giving up after the search for candidates would cost some 30% of that again. Nor can the
sample ask how well the block compresses: Illumina BAM (+8.8% size, 2.4 times level 1's speed) and
a BCF of eight samples (+13%, 2.1 times) make the same trade, with as many repeats in both. So it
recognises the formats:

- VCF is text with at least 1% of `\t;=|:/`. Long inserted sequences have fewer, and stay with
  the fast parser, which makes them smaller.
- BCF has almost none of the bytes `82`, `84` and `88`, which are pairs of bases in BAM. That
  leaves the parts of a BAM block with no bases near. BCF has zeros from its fixed fields, well over
  twice as many as ones (methylation's `ML` tags have as many ones), among other small numbers
  (a basecaller's move table has nothing else), and few commas (`MM` tags are full of them). Or
  nearly all of it is genotypes, whose phase bit repeats every second byte (in the qualities of
  poor Nanopore reads, which use the same values, it does not).

Speed and size with it, per-block best times, 200 blocks from each file, 4 to 8 processes:

| | Files | To level 1 | Speed / level 1 | Size |
|---|---:|---:|---:|---:|
| VCF and BCF, for choosing the rule | 10 | 100%, but 62% of `sniffles-sv` | 0.97–1.00×, 1.21× | 0.00%, −4.6% |
| VCF and BCF, others | 26 | 93–100% | 0.97–1.01× | −1.1% to +0.09% |
| Synthetic BCF (4,000 samples, haploid, 16-bit genotypes) | 4 | 97–100% | 0.95–0.98× | 0.00% to +0.44% |

| Against the fast level without it | Files | To level 1 | Speed | Size |
|---|---:|---:|---:|---:|
| The eight long-read BAMs above | 8 | 0–0.5% | 0.980–0.992× | up to +0.04% |
| Other long-read BAMs | 24 | 0–1.5% | 0.974–1.00× | up to +0.02% |
| Illumina and other short reads | 6 | 0–1% | 0.973–0.994× | the same or smaller |

By the same measure it is still ahead of ISA-L's level 1 on the eight (1.07–1.34×), and on 22 of the
24 others: not on assembled contigs (0.84×), and level with it on one of subtelomeres (1.00×).
`benches/isal`, which times whole passes, puts the closest of the eight at 1.04–1.05× (`ont.safe`,
1.05–1.06× before; 1.02–1.03× on its middle 4 MB) and 1.06× (`pb.safe`), and the others at
1.22–1.45×.

"Others" is not one clean test. The rule was fixed on 20 files and then met all targets on 17
unseen variant files, but sent 73% and 12% of two Nanopore files' blocks to level 1 (move tables).
Two more rounds of unseen files each found one more kind: BCFs with missing and haploid genotypes,
and very poor ultra-long reads. So some of the "others" changed the rule. After its last change,
only its choices were checked on unseen files, 32 BAMs: at most 2.2% of blocks went to level 1, or
the header alone in three files of about 20 blocks.

It gives up speed where size was not the problem. On gVCF and on callers' VCFs the fast parser is
2.5–3 times as fast as level 1, with output from 9% larger to 1% smaller by the file. Illumina
FASTQ and SAM text have as many separators as VCF, and go to level 1 too.

**Should it be the default?**

*In a pipeline that writes long-read BAM:* yes, as that pipeline's own choice, on CPUs with AVX2.
Raw HiFi and ONT come out 6–11% smaller than at level 1 at 2.5–2.8 times the speed, and within 2%
of level 6's size at about 6 times its speed. Two conditions: if the qualities are binned, ONT
output can be larger (in the part timed, 6% more than level 1's and 18% more than level 6's), so
choose by whether size or speed matters; and on another CPU, measure first, since only Alder Lake
and Zen 5 have been tried. Without AVX2, keep an ordinary level.

*In the crate:* yes. Level 1 uses it where the CPU has AVX2 and the input fits, because long reads
are what zflate is tuned for first. Its costs:

- Level 1 gives different bytes on different machines. `try_new_fast` gives the same on all.
- A level 1 compressor takes about 1.6 MB, not 1.06 MB.
- Illumina BAM is about 9% larger, and parts of binned ONT up to 6%. Of the 24 other long-read
  BAMs above, 17 are smaller, by 1–12%, and three up to 2% larger. The other four are 6–9% larger;
  their reads are short (90–240 bases on average).
- The measurements here are from one microarchitecture (Alder Lake). On Zen 5 (Ryzen 9 9950X,
  Linux under WSL) a tester reports level 1 at about 3 times libdeflate's speed, with output about
  3% smaller, on one PacBio and one Nanopore BAM. On Alder Lake it was 2.7–2.9 times on long reads,
  so AMD's gathers did not cost it its lead there. That report has no comparison with ISA-L. Older
  AMD CPUs, whose gathers are slower, and Xeons have not been tried.
- Without AVX2, and on aarch64, level 1 is as before: the portable code is often slower.
- Which inputs are BCF or VCF is a guess that has been wrong on new kinds of files (above). A
  wrong one costs up to 15% in size, or half of the speed.

In the tables here, "level 1" is the one without the fast parser.

**What made it faster than ISA-L.** The first version was 1.4–1.6 times as fast as level 1. Each
of these was measured on its own, on the tuning files and later `pb.safe`. Times are in cycles a
byte:

| Change | Speed | Size |
|---|---|---|
| Insert half of the positions in the hash table | −0.45 cycles | larger; the next one pays for it |
| Hash six bytes, not four | the same | −1.5% Illumina, −4.3% HiFi, −2.3% ONT |
| Code chunks (4 KiB then) as literals alone where that is likely smaller | faster: a quarter to half of long reads' chunks skip the parse | −2% to −6% on long reads |
| Codeword lengths from logarithms, not a Huffman tree | 10,000 → 4,900 cycles a block | under +0.1% |
| Look up tokens in batches of 128, then write their bits | +4–5% on `pb.safe` | none |
| Compare 64 bytes a step, not 32; take 16 literals, not 8 | −0.3; −0.1 to −0.3 cycles | none |
| Count lengths by range; write tokens without copying them | small | none |
| Tables that start with a cache line | +0.5–3% | none |

Then, for long reads (measured on `long.bam`, `pb.safe` and two ONT files, at the split costs
of the time):

| Change | Speed | Size |
|---|---|---|
| Chunks of 2 KiB, not 4, with cheaper splits between them | −2% to −3% | −0.8% to −1.9% |
| Hash seven bytes, not six | 0 to +3% | −0.1% to −0.5%; Illumina +0.5% to +0.7% |
| Build the codes and their run lengths with fewer branches | +1% to +4% | under +0.1% |

The batches are for the gathers: a store's address depends on the lengths of all tokens before
it, and a gather appears to wait for the addresses of earlier stores, so that eight tokens took
40 cycles one after another. That is inferred from timings; the counters were not available.

Which half is inserted matters. With the odd positions only, genotypes, which repeat every four
bytes, always find a far copy with the same parity, or none: `kg.vcf.gz` came out 2.2 times as
large as level 1's. Odd ones of eight, then even ones of the next eight, cost no time, and a
test keeps it so.

What did not help: a branch-free exact Huffman builder; joining four tokens before writing them;
finding candidates with gathers; skipping the search inside long matches, or searching on
demand; extending matches backwards; inserting one position in four (−0.17 cycles, +8%
Illumina); splitting by L1 distance; counting a sample of the literals (−0.15 to −0.35 cycles,
+0.6–1.4%); software prefetching. A table of 2^14 entries is 0.1–0.6% smaller, but level
with ISA-L on `pb.safe`; with 2^12 the output is up to 1.6% larger for 0–3% speed. For long reads
again: one position in four is 31% larger on `pb.safe`; a larger sample of the literals costs 4%
and saves nothing; other limits for all-literal chunks trade HiFi for ONT.

**What ISA-L's ideas give, one at a time**, in level 1's own structure (tuning files: Illumina,
HiFi, ONT):

| Change to level 1 | Speed | Size |
|---|---|---|
| One candidate a bucket | 1.13×, 1.15×, 1.15× | +2.4%, +0.7%, +1.0% |
| … and 16-bit entries, 8K of them | 1.14×, 1.05×, 1.01× | +3.4%, +1.1%, +1.5% |
| … and 16-bit entries, 32K of them | 1.22×, 1.07×, 0.96× | +2.6%, +0.7%, +1.0% |
| Two inserts a match | 1.21×, 1.15×, 1.14× | +6.9%, +2.8%, +1.8% |
| One candidate and two inserts | 1.48×, 1.40×, 1.35× | +9.4%, +3.7%, +2.9% |
| Tokens to bits with AVX2 (in the new parser) | 6.3 → about 4.6 cycles a token | none |

The greedy parse is not on the list: level 1 has it already.

**Why the new structure.** ISA-L makes about as many matches as level 1, so it is not doing
less. Level 1 takes over 100 cycles a match: on long reads two matches in three follow another
at once, and nearly half are 4 bytes long, and the CPU predicts neither. Making one step free of
branches was not enough, because each step then waits for the one before it, about 65 cycles of
loads in a row. Four chunks parsed in turn fill that wait. The steps, in cycles a byte on HiFi,
in the first version:

| | Parse |
|---|---:|
| One chunk at a time | 5.7 |
| Four fixed quarters of the input | 3.5–4.0 |
| Four lanes, each taking the next 4 KiB chunk when it is done | 2.9 |
| … with a last hidden branch removed | 2.6 |

LLVM puts that branch back however the condition is written, since most of a step is unused
without a match; an empty `asm!` hides the value from it.

**Block splitting** is where much of the size comes from. A HiFi read is its bases and then its
qualities, which share no code well: levels 3 to 5 make 4–5 blocks of 64 KiB, level 1 makes one
or two. Here neighbouring chunks are separate blocks if that saves 700 bits (`SPLIT_COST`) where
either is all literals, and 2,500 (`MATCHED_SPLIT_COST`) where both have matches. At 2,000 for
the second, PacBio output is another 0.2–0.4% smaller, but single runs on `pb.safe` were slower
than ISA-L; at 500 and 1,000, it is 2% smaller, and `pb.safe` no faster than ISA-L.

**Not done:** other CPUs; AVX-512; NEON; a lazy parse, which the
first version had (0.4–1.7% smaller, 11–17% slower).

### Levels 3 and 4 parse lazily too

Level 5's lazy parser without 3-byte matches made level 4 pointless on BAM: its greedy parse,
with 3-byte matches and a second hash table, was slower than level 5 on most files (last column
below), and its output was larger on all. Levels 3 and 4 now use level 5's parser with shallower
searches:

| Level | Before: search, nice length | Now: search, look-ahead, nice length |
|---|---|---|
| 3 | greedy, 12, 14 | 6, 1, 30 |
| 4 | greedy, 16, 30 | 8, 2, 48 |
| 5 | lazy, 12, 3, 48 | the same |

Speed and size against the same level before the change (last column: level 5 against the old
level 4). Same machine and method as above; 7 rounds and 3–4 MB windows for BAM, 5 rounds and 2
MB for BCF and VCF, 5 rounds and 6 MB for text. These speeds are from a second run: the first,
up to 0.05 higher on BAM, was made while more was running on the machine. Two Miri processes ran
on other cores during the second. The old levels' sizes were libdeflate's to within 0.2%.

| File | Level 3 | Level 4 | Level 5 against old 4 |
|---|---:|---:|---:|
| Illumina, chr20 | 1.10×, −0.6% | 1.15×, −0.4% | 1.07×, −1.3% |
| HiFi, chr22 | 1.09×, −1.2% | 1.14×, −0.7% | 1.06×, −1.0% |
| ONT, chr20 | 1.05×, −0.7% | 1.04×, −0.7% | 1.00×, −1.0% |
| *Held out:* Illumina (WhatsHap) | 1.12×, −0.8% | 1.18×, −0.6% | 1.09×, −1.4% |
| PacBio (`pb.safe`) | 1.06×, −1.3% | 1.17×, −0.9% | 1.10×, −1.3% |
| HiFi, Revio HG002 | 1.10×, −0.9% | 1.15×, −0.4% | 1.07×, −0.7% |
| ONT (WhatsHap) | 1.05×, −0.5% | 1.04×, −0.5% | 1.00×, −0.9% |
| ONT with methylation, HG002 | 1.04×, +0.1% | 1.01×, +0.1% | 0.97×, −0.3% |
| ONT, chrX and chrY | 1.06×, −0.6% | 1.04×, −0.6% | 0.99×, −0.9% |
| FASTA (GRCh38, 6 MB) | 1.35×, −2.3% | 1.98×, +3.7% | 1.62×, +5.1% |
| FASTQ, Illumina | 1.04×, −1.3% | 1.10×, −1.1% | 1.01×, −2.6% |
| FASTQ, HiFi | 1.14×, +3.3% | 1.50×, +6.9% | 1.32×, +4.7% |
| SAM text, Illumina | 1.03×, −1.6% | 1.09×, −1.4% | 1.01×, −2.7% |
| SAM text, HiFi | 1.13×, +3.4% | 1.41×, +6.6% | 1.27×, +4.3% |
| `giab.bcf` | 1.33×, −2.5% | 1.37×, +3.1% | 1.31×, +0.6% |
| `kg.bcf` | 1.47×, −0.2% | 1.49×, 0.0% | 1.40×, −1.1% |
| `kg.vcf.gz` | 1.52×, +2.2% | 1.55×, −0.6% | 1.42×, −3.1% |
| `single.vcf.gz` | 1.30×, −7.7% | 1.32×, +1.4% | 1.31×, −2.7% |

The price is on DNA as text, where long chains of 4-byte matches hide a few longer ones: the old
depth of 16 found them, at 50–70% of the new speed. Level 5 has the same weakness, and
had it before.

libdeflate lowers its minimum match length for shallow searches, to 5 bytes below a depth of 10.
With that rule, 4 KB of random bases came out 10% larger at levels 3 and 4, so the lazy parser
takes the minimum for a depth of at least 10.

### Level 2 too, and matches or literals at levels 2 to 9

Level 2 (greedy, 6, 10) became lazy at (4, 1, 30): 1.07 to 1.24 times as fast on Illumina BAM, BCF,
VCF and program text, and 1.6% to 8.2% smaller. The greedy parser is gone.

With AVX2, levels 2 to 9 then took over level 1's choice between matches and literals for each
2 KiB, in [`searched.rs`](../src/deflate/fast/searched.rs), because level 1's long-read BAMs were
smaller than those of levels 2 to 5. Its figures are in the changelog. What was tried:

- The choice by the entropy of each chunk's symbols, then again under the block's own codes.
- Level 1's guess, before any search, at levels 2 and 3: chunks that look better as literals are
  not searched, which is where the speed on long reads comes from.
- Block ends by dynamic programming at levels 7 to 9, with ends only every 256 symbols: without
  that limit, VCF took up to 24% longer.
- For levels 2 to 5, only inputs that look like long reads: on others level 5 became
  slower for little, and VCF grew.
- A bias towards matches in the choice, and a greedy parse at level 5: dropped.

### A level 1 for BCF and VCF

The fast parser looks for a match at every position, which pays on BAM. BCF and VCF compress 10 to
40 times: nearly all of it is in matches, and the time goes to finding the longest quickly.
[`quick.rs`](../src/deflate/fast/quick.rs) goes from match to match:

- A table of 4,096 entries, cleared for each block, each with the latest two positions with the
  same hash of five bytes, in one word. Both are compared, 32 bytes at a time with AVX2.
- One step of look-ahead for matches shorter than 16 bytes: 1% to 4% smaller, and up to 6% slower.
- Three positions near each match's end go in the table too. A cohort's VCF takes four bytes for a
  genotype, so an allele can be at any of four phases from the last like it. Only with the position
  four back from the end is the output smaller than libdeflate's level 1.
- Blocks as at levels 2 to 6, from chunks of 2 KiB with their symbols counted.

With four bytes in the hash, a single-sample VCF was 2.3% larger. With a table of 8,192 entries, an
early version's output was 2% larger than with 4,096: what it finds more is farther back.
