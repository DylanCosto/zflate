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
| 2–4 | hash chains (3- and 4-byte hashes) | greedy | split by statistics, at most 300,000 bytes |
| 5–7 | hash chains | lazy (one step) | as 2–4 |
| 8–9 | hash chains | lazy (two steps) | as 2–4 |
| 10–12 | binary trees | near-optimal, iterated costs | as 2–4 |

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
Levels 2–4 and 6–9 keep libdeflate's minimum.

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

ISA-L 2.32.1's level 1 is 1.9–2.1 times as fast as zflate's on BAM, with output 1.4–9% larger.
The feature `fast-level1` adds `Compressor::try_new_fast`, a greedy level 1 for inputs up to
65,535 bytes that is faster than ISA-L's on every BAM measured, with smaller output. The
ordinary level 1 is as it was, and compresses longer inputs for this one too.

**Results.** i5-12600K, one pinned P-core, each BGZF block compressed on its own, the first 8 MB
of each file. Each number is the median of 20 processes for BAM and 10 for the rest, half of
them on each of two cores; a process takes the best of 5 rounds, with the three compressors in a
mixed order. The range is over the processes. libdeflate decoded every output, and the bytes
were compared. The limits in the code were fitted to the first three files, but the held-out
ones were looked at during the work, and `pb.safe`, the closest race, decided how much speed was
left to trade for size. The desktop and a process monitor were running.

| File | Level 1, MiB/s | ISA-L 1 | Fast | Fast / ISA-L (range) | Size | Fast / level 1 | Size |
|---|---:|---:|---:|---:|---:|---:|---:|
| Illumina, chr20 | 385 | 773 | 958 | 1.23× (1.17–1.26) | −0.1% | 2.50× | +7.9% |
| HiFi, chr22 | 281 | 553 | 704 | 1.27× (1.25–1.30) | −12.2% | 2.52× | −9.9% |
| ONT, chr20 | 260 | 511 | 658 | 1.29× (1.21–1.32) | −7.7% | 2.55× | −6.5% |
| *Held out:* Illumina (WhatsHap) | 440 | 865 | 1006 | 1.16× (1.09–1.20) | −1.1% | 2.29× | +7.9% |
| PacBio (`pb.safe`) | 359 | 752 | 798 | 1.06× (0.99–1.08) | −9.8% | 2.22× | −6.6% |
| HiFi, Revio HG002 | 313 | 618 | 754 | 1.22× (1.08–1.23) | −11.9% | 2.40× | −9.7% |
| ONT (WhatsHap) | 249 | 490 | 634 | 1.29× (1.26–1.38) | −8.1% | 2.54× | −6.7% |
| ONT with methylation, HG002 | 236 | 456 | 639 | 1.40× (1.29–1.44) | −6.3% | 2.70× | −4.5% |
| ONT, chrX and chrY | 238 | 469 | 639 | 1.35× (1.26–1.39) | −8.6% | 2.68× | −7.1% |

One of `pb.safe`'s 20 processes was slower than ISA-L. In 40 more, run one at a time, none was
(median 1.06, range 1.02–1.11), so it was probably disturbed.

| File | Level 1, MiB/s | ISA-L 1 | Fast | Fast / ISA-L (range) | Size | Fast / level 1 | Size |
|---|---:|---:|---:|---:|---:|---:|---:|
| `giab.bcf` | 698 | 1495 | 1177 | 0.79× (0.77–0.80) | +9.1% | 1.69× | +10.1% |
| `kg.bcf` | 1088 | 1838 | 1278 | 0.70× (0.68–0.70) | −5.5% | 1.18× | +5.0% |
| `kg.vcf.gz` | 1296 | 2449 | 1419 | 0.58× (0.57–0.58) | +2.3% | 1.09× | +14.2% |
| `single.vcf.gz` | 683 | 1870 | 1208 | 0.65× (0.62–0.66) | +10.8% | 1.76× | +3.5% |
| FASTA (GRCh38) | 286 | 537 | 799 | 1.49× (1.45–1.57) | −13.6% | 2.78× | −11.8% |
| FASTQ, Illumina | 454 | 976 | 1057 | 1.08× (1.02–1.10) | −8.8% | 2.32× | +2.3% |
| FASTQ, HiFi | 318 | 599 | 762 | 1.27× (1.26–1.29) | −12.7% | 2.41× | −9.5% |
| SAM text, Illumina | 408 | 898 | 1031 | 1.14× (1.12–1.18) | −7.0% | 2.51× | +2.1% |
| SAM text, HiFi | 314 | 599 | 767 | 1.29× (1.24–1.33) | −12.3% | 2.45× | −9.2% |

Without AVX2 (`force-portable`, x86-64) it is slower than level 1 on short reads and variants:
0.89–0.94 times its speed on the Illumina BAMs and FASTQ, 1.00–1.37 times on long-read BAMs,
1.48 on FASTA, 0.70 on `giab.bcf` and 0.41 on `kg.vcf.gz`. A compressor takes 1.58 MB, against
1.06 for level 1.

**Should it be the default?** No, neither level 1 for everyone nor chosen automatically:

- Its output is not always smaller. Against level 1 it is 8% larger on Illumina BAM and 4–14% on
  BCF and VCF. It buys 2.3–2.5 times the speed with that on short reads, but only 1.1–1.8 times
  on variants. That is a user's choice.
- It has been measured on one microarchitecture. AMD's gathers and store forwarding differ, and
  aarch64 gets the portable code, which nothing here says is faster than level 1 there.
- Choosing by CPU would make the same call give different bytes on different machines, and
  choosing by content needs a detector that is itself a risk: the first version of this parser
  that beat ISA-L doubled one VCF's size (below).
- Only inputs up to 65,535 bytes are covered.

It suits BGZF writers that know they write BAM, or FASTA, FASTQ or SAM text, and want speed. For
long reads and FASTA it is better than level 1 in both ways, so those could use it by default
once AMD, a Xeon and an Arm CPU have been measured.

**What made it faster than ISA-L.** The first version was 1.4–1.6 times as fast as level 1. Each
of these was measured on its own, on the tuning files and later `pb.safe`. Times are in cycles a
byte:

| Change | Speed | Size |
|---|---|---|
| Insert half of the positions in the hash table | −0.45 cycles | larger; the next one pays for it |
| Hash six bytes, not four | the same | −1.5% Illumina, −4.3% HiFi, −2.3% ONT |
| Code 4 KiB chunks as literals alone where that is likely smaller | faster: a quarter to half of long reads' chunks skip the parse | −2% to −6% on long reads |
| Codeword lengths from logarithms, not a Huffman tree | 10,000 → 4,900 cycles a block | under +0.1% |
| Look up tokens in batches of 128, then write their bits | +4–5% on `pb.safe` | none |
| Compare 64 bytes a step, not 32; take 16 literals, not 8 | −0.3; −0.1 to −0.3 cycles | none |
| Count lengths by range; write tokens without copying them | small | none |
| Tables that start with a cache line | +0.5–3% | none |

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
+0.6–1.4%); software prefetching. A table of 2^14 entries is 0.2–0.4% smaller, but lost to ISA-L
on `pb.safe`; with 2^12 the output is up to 1% larger for 0–3% speed.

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
either is all literals, and 3,000 (`MATCHED_SPLIT_COST`) where both have matches. At 2,000 for
the second, HiFi output is another 0.7% or so smaller, but `pb.safe` only 3% ahead of ISA-L.

**Not done:** variant files; other CPUs; NEON; a lazy parse, which the first version had
(0.4–1.7% smaller, 11–17% slower).
