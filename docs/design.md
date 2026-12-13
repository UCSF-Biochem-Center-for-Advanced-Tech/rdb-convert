# Design notes

## Goal

Replace the XOOS custom-adapter-design workaround for P5-converted Illumina libraries
(run `20261123_SEQ1022_Q1_R3_ABLG_V3-DG_P5-conversion_82700956J`) with a CAT-owned tool.

## Read structure (simplex, P5-first, as observed)

```
[C]AACAAT  P5 (AATGATACGGCGACCACCGAGATCTACAC)  i5  <read-1 constant>  insert  [<3' constant>  [i7]  rc(P7)]
```

- Runway reads `AACAAT` instead of `CAACAAT` in about half the reads: anchor on P5, not position 0.
- Index lengths vary by 1-2 bases in a few percent of reads (SBX indels).
- Most reads end before the 3' adapter (ABLG: 56% full length; Liu: 11%).
- `sbx10x` found that each SBX run is orientation-pure but can be either strand: detect per file.

Library types seen so far:

| Library | Read-1 constant | 3' constant before i7 | i7 |
|---|---|---|---|
| 10x Flex (ABLG01) | TruSeq R1 `ACACTCTTTCCCTACACGACGCTCTTCCGATCT` | GEX: small RNA R2 `TGGAATTCTCGGGTGCCAAGGAACTCCAGTCAC`; GDO: TruSeq R2 `AGATCGGAAGAGCACACGTCTGAACTCCAGTCAC` | yes (10 bp, as written in the sheet) |
| Liu V3 dual guide | `CGCGTATCCCTTGGAGAACCACCTTGTTGG` | `GTTTAAGAGCTAAGCTGGAAACAGCCGGCCGC` | none |

i5 orientation differs by project in the same run (R3, 1 M reads, exact matches): ABLG01's
sheet i5 appears reverse-complemented in the reads (72,027 reads, none as written), Liu's appears
as written (91,215 reads, none reverse-complemented). The facility's note: SBX reads i5 forward,
not in the reverse-complement form used on the NovaSeq, so sheets written for the NovaSeq need
reverse-complementing. Orientation is therefore set per project (or detected in the pre-scan),
never per run. 3' adapter pairing checked the same way: GEX i7 preceded by small RNA R2 (3,950
exact), GDO i7 by TruSeq R2 (192 exact); an earlier version of this table had them swapped.

## Pipeline

1. Detect read orientation per file.
2. Route each read to a library type by the read-1 constant after P5 (edit distance <= 3, within the first ~70 bp).
3. Extract i5 between P5 and the constant; match to the sample sheet by edit distance (indels allowed).
4. If the read reaches the 3' end, extract i7 (when the library has one) to confirm; allow alternative 3' constants.
5. Assign on i5 alone when it is unique in the sheet.
6. Trim 5' through the read-1 constant, and 3' at the read-through adapter.
7. Write per-project / per-sample FASTQ, unassigned and failed reads, metrics and provenance.

Load-time checks: minimum indel-aware edit distance between sample indexes.

## Output layout (mimics bcl-convert)

One command. With no sample sheet every read goes to `Undetermined`; with a
BCL Convert-format sample sheet reads are demultiplexed into samples.

- `<out>/<Sample_Project>/{Sample_ID}_S{n}_L{lane:03}_SBX_001.fastq.gz`: bcl-convert's
  layout with `SBX` in place of the read type `R1`. Anyone seeing the file can tell it is not
  Illumina data, while the sample name (everything before `_S{n}_`), S number and lane still
  parse the usual way. Strict R1/R2 parsers (Cell Ranger) reject it, which is right: they
  cannot use a single full-length SBX read as-is. `--illumina-names` writes `_R1_` instead.
- Lane = the physical sensor-module lane, read from the run's `*.summary.json`
  (`Sensor Module` -> `Sensor Module Lane number used for the run queue`). Every
  run so far is lane 1, but the field implies modules with several lanes, so it
  is never hard-coded. If a run's RDBs ever span several lanes, files split by
  lane as bcl-convert does; `--no-lane-splitting` merges them.
- Devices (the four basecalling GPUs, see rdb-format.md) are merged by default:
  each one is an interleaved quarter of the same sensor, not a physical region.
  `--split-by-device` (for troubleshooting a GPU) adds a `_D{device+1:02}` field:
  `{Sample_ID}_S{n}_L001_D01_SBX_001.fastq.gz`.
- `Undetermined_S0_L{lane:03}_SBX_001.fastq.gz` for unassigned reads.
- Read name: Roche name kept, plus an Illumina-style comment ` 1:N:0:<i7>+<i5>`.
- `Reports/`: `Demultiplex_Stats.csv`, `Top_Unknown_Barcodes.csv`,
  `Adapter_Metrics.csv`, `fastq_list.csv`, copy of the sample sheet; same file
  names and columns as bcl-convert.
- Option names follow bcl-convert where the meaning carries over
  (`BarcodeMismatchesIndex1/2`, `MinimumTrimmedReadLength`, gzip level).
- The current one-FASTQ-per-RDB dump stays only as a debug mode for comparison
  with XOOS `raw_failed`.

Not copied from XOOS: one part file per input RDB per sample (about 1,100 parts
per sample, part numbers not aligned across samples).
Not copied from morselle: R1/R2 pairing, single-gzip-member output and
`--split`, which exist for Cell Ranger.

## Worker strategy (implemented, src/convert.rs)

- Indexers (32 threads) read only block headers (4 KiB + read count), whole files in
  parallel: a header read takes ~16 ms uncached on /slow-garfield and each one gives the next
  block's position, so indexing one header after another set the pace of a whole run (EO run:
  339 s with a single indexer, 76 s with 32).
- A sequencer queues blocks in run order; readers (default 16) take a pooled buffer, then the
  next block, and read it with one positioned read. All readers work on the next blocks the
  writers need, so reading is parallel even within a file. (A first version gave each reader
  its own file; with output in run order, only the reader of the earliest file could
  progress.)
- Workers (default all cores) format and BGZF-compress 8,192-read chunks with their own
  libdeflate compressor. An orderer releases chunks in (input, block, chunk) order to writer
  threads (default 8, each owning a group of output files). Output is byte-identical for any
  thread counts.
- Memory is a fixed pool of 2 block buffers per reader; a buffer returns once its last chunk is
  written. Readers take a buffer before a block, so the earliest unfinished block always has
  one: no deadlock.
- Measured (256-core host, input on /slow-garfield, uncached):

  | Run | Reads | Time | Rate | Peak memory |
  |---|---|---|---|---|
  | EO_Pool_2, to disk (62 GB output) | 1.17 B | 76 s | 15.4 M/s | 1.6 GB |
  | PhiX_Ladder_USER (2.8 TB RDB), output discarded | 24.06 B | 19.9 min | 20.1 M/s | 7.6 GB |

  The first version (one reader) ran at 1.5-2.5 M reads/s, about 3-4.5 h for the second run.
- For demultiplexing, per-worker per-sample buffers (as in morselle) and per-sample BGZF pieces
  sent through the same orderer.

## Validation baseline

XOOS demux 1.2.0 with custom designs, 200k reads per library (scratchpad, not durable):
ABLG 95.8% assigned (GEX 91.3%, GDO 4.5%); Liu 94.0% assigned across 9 samples.
Also compare against CAT's i5 counts in each project README.

## Conversion validated against XOOS (2026-12-09)

Seven runs on /slow-garfield/roche (three EO runs processed by XOOS as duplex SBX-D; four
2026-11-23 runs processed with YS):

- Read totals from RDB headers equal XOOS `run_stats.tsv` `total_reads` for all seven runs
  (695,773,335 to 29,241,179,327).
- 84 RDBs (first, middle and last of each device, each run) converted with `--per-rdb` and
  compared read by read with the matching XOOS `raw_failed` file: 1,056,631,430 XOOS reads,
  every one present, identical (sequence and quality) and in the same order. Our extra reads
  (0 for EO runs, 0.04-0.09% otherwise) are all >= 50 bp: the reads XOOS assigned to samples.
- Whole runs through the pipeline give XOOS's totals exactly (EO_pool2_SLR 1,276,208,438;
  EO_Pool_2 1,166,946,238; PhiX_Ladder_USER 24,061,319,678).
- XOOS links for the EO runs were renumbered `input-links/PrimaryAnalysis_N.rdb`, device by
  device (N = device x 368 + chunk); the pairing was recovered from read cycle and cell ids.

## Demultiplexing (first version, 2026-12-09)

Code: `src/template.rs` (template language), `src/config.rs` (run TOML, checks),
`src/align.rs` (Myers bit-parallel matching), `src/demux.rs` (per-read calls and counts),
`src/convert.rs` (workers write each read to its sample's file; same ordered pipeline, so
output is byte-identical at any thread count). `examples/demux_debug.rs` explains unassigned
reads.

Rules as built:

- Structure: each structure's 5' constants are searched in windows set by the elements before
  them (the first within the lead range, +-3 bases slack). Fewest edits wins; a tie goes to the
  structure whose indexes match, else `ambiguous_structure`.
- Indexes: the slot is what lies between the constants around it. Each sample's index is
  searched for within the slot widened by 2 bases each side (edit distance). Comparing the cut
  slot directly lost ~20% of reads: an error at a junction moves a constant's end by 1-3 bases.
- Full / partial: full if the 3' adapter is found after the insert start, or the read ends in
  at least `min_adapter_overlap` (6) bases of it (one mismatch per 10 bases), or a later
  constant (P7) is found. R3: ends in 1-4 adapter bases occur at chance rates, 6+ do not.
  0.4.0: also the whole adapter ending the read (5 bases slack) with up to 30% edits. Libraries
  with nothing added at the far end (oligo and amplicon pools) name their own last bases with
  `{keep:NAME}`: full when the read ends with them, kept in the insert; reads of structures
  with nothing after `[ins]` are *open* (full/partial unknowable; XOOS: partial). See README,
  "Full, partial or open".
- Error tolerance: SBX reads carry many errors in their first ~80 bases. At 10% of a constant's
  length, a third of R3 reads had no structure; 20% (5') / 15% (3') halved that.
- Undetermined reads are written untrimmed, with reasons counted.

R3 results (16 whole RDBs, 636 M reads, 42.6 s, 15 M reads/s, 16.5 GB peak memory): 82.5%
assigned. ABLG01: GEX 36.1%, GDO 1.7% of reads, about 79% full; GEX reads carry the small RNA
R2 adapter (173,507 vs 60 in 800k reads), GDO TruSeq R2. Liu: 9 samples 3.4-6.4% each, about
17.6% full: the insert is the whole dual-guide cassette (guide 1, a modified scaffold
`GTTTCAGAGCTA...` in 63% of reads, guide 2, then `Liu_3p` about 300 bases in), so only long
reads reach it. Unassigned: 14.7% no structure (5' too damaged or absent), 2.7% indexes off by
2+ edits. A recurring ABLG i7-slot sequence (`GTTATGGGTG`, `TATGTTATGG`) matches no sample;
worth checking whether a sample is missing from the sheet.

### Reads from either end, and auto index orientation (2026-12-09)

Two separate questions. *Index orientation* is about the sample sheet: is each index written
as it appears in the read or reverse-complemented? `auto` decides per project and slot from
the first 200k reads: for each read of the project's structure, does some sample's index match
the slot as written, reverse-complemented, or both. It needs 100+ reads and a 5x margin, else
it stops and asks. R3 with every slot on auto: ABLG01 i5 revcomp (0 vs 71,167 reads), ABLG01
i7 as written (47,284 vs 5), Liu i5 as written (82,839 vs 9,800); output identical to the
hand-set config; about 0.6 s extra.

*Strands* is about the molecules: `strands = "both"` adds the reversed template (elements in
reverse order, constants reverse-complemented, the lead kept first; constants on its new 5'
side required and at the 5' error rate). Reads matching it are compared with reverse-
complemented sample indexes and, by default, written reverse-complemented (header indexes
too), so a sample's reads share a strand. The forward 3' side must describe the molecule to
its end, since that is what such reads start with. R3 (P5-converted) has almost none: 19 of
800k reads, and about 20 Undetermined reads start with P7.

### Built-in structures and sample-sheet import (2026-12-09)

Built-ins (`src/template.rs`, `builtin_structures`) cover TruSeq dual/single, Nextera dual and
TruSeq small RNA, with index lengths from the project's samples. `sheet2toml` drafts a run TOML
from a BCL Convert sheet for review; orientations are left `auto`. On R3 (ABLG01 rows as a v2
sheet), the draft ran unchanged: auto chose i5 revcomp, i7 as written; GEX 31.2% / GDO 1.4% of
reads, but GEX only 56% full because the built-in lists TruSeq R2 only, which is why the draft
says to review the structure.

Future: UMIs and cell barcodes (`[umi:N]`, `[cb:N]`), written to the read header.

### Three-way comparison on CAT02 (2026-12-10)

CAT02 (10x Multiome GEX, 14 libraries, TruSeq dual index, run1 read from the P7 end), raw
FASTQ chunk 1 of all four devices: 120,431,783 reads. Config from `sheet2toml
CE15204_bclconvert_input.csv=TruSeq_dual` plus `strands = "both"`; auto orientation chose i5
reverse-complemented, i7 as written (the sheet says Index2ColumnReverseComplement). XOOS demux
1.2.0 with a custom P7-first design (`P7X-DX-TRUSEQ`); morselle 0.8.2 `extract` with the sheet
and the ARC whitelist.

| | Assigned to a library | Written | Time (64 threads) |
|---|---|---|---|
| rdb-convert | 85.7% | 80.8% (>= 50 bp trimmed) | 70 s |
| XOOS demux | 85.3% | 81.0% | 73 s |
| morselle (index demux, before its cell-barcode gate) | 62.1% | 40.6% (pairs) | 75 s |

Per read (1-in-50 sample by name hash): rdb-convert and XOOS put 79.1% in the same library,
0.05% in different ones, 1.6% / 1.8% only one of them. Libraries rank identically in all
three. Two rdb-convert fixes came out of this (see CHANGELOG): a matcher that ended
adapters early, and the unique rule rejecting reads whose second index had 2+ errors. Before
them rdb-convert wrote 77.7%. On R3 the same fixes raise assignment from 72.3% to 77.9%.

The delivered CAT02 `demuxed_fastqs` (provenance unconfirmed) cannot be compared read by read:
read names are sensor-well ids reused across chunks and runs; `S000001` starts with device 0
chunk 1 but its end is in none of device 0/1 chunks 1-8 of either run. In aggregate it assigns
96.6% of a chunk's worth of reads, unevenly (V6, M5, M6-2 +28-37% over XOOS; V2, M2, V7, M7
within 3%).

Remaining unassigned in rdb-convert: 12.1% no structure (P7 or the R2 adapter not found within
the allowed errors, or runway over 10 bases), 1.3% no index match, 0.8% conflicts.


### Precision against Illumina, and whether the second index matters (2026-12-10)

Truth: the same CAT02 libraries sequenced on Illumina (lane 3). A full SBX read's first 28 bp
(cell barcode + UMI) name one molecule; looked up exactly in each library's Illumina R1. Cell
barcode alone is not usable as truth here (the 14 libraries' cells cover 42% of the 737K
whitelist; chance hits made 7% of reads look wrong).

| Reads | Right library |
|---|---|
| Both indexes match | 99.30% |
| Assigned on one index, the other matching no sample (0.3.1 rule) | 98.10% |
| Recovered by 30% instead of 20% errors in 5' constants | 98.6% |
| Recovered by placing indexes from one 5' constant | 98.4% |

Index conflicts (i7 and i5 name different samples, 0.85% of reads): Illumina agrees with i5
in 70.4%, with i7 (the first index of a P7-first run) in 28.7%, neither 0.9%. Not read
errors: the sheet's i7s (and i5s) are at least 3 edits apart, and in 88.5% of the i5-right
conflicts the observed i7 matches the other sample's i7 exactly (98.1% are 3+ edits from the
true sample's). The molecules carry a swapped end, most likely from amplifying pooled
libraries (conversion), the same mechanism as Illumina index hopping. So the second index is
kept and conflicts stay Undetermined. Partial reads (about 37% of assigned on CAT02) carry
the same swaps undetected: about 0.6% of them, 0.2% of all reads.

No-structure reads (12.1% before these changes), 1-in-60 sample: 27% under 60 bp, 41% with
no library constant, 13% with only the 3' constants, ~8% with one 5' constant intact, ~13%
recovered by the 30% rate. With both changes no_structure is 8.0%.

## Chimeric reads (2026-12-13)

500k raw reads per run, searched for a second read start (runway, or P5 for converted
Illumina libraries) at least 15 bases after the opening one; mismatch-only matching, so the
counts are lower bounds. Second starts: 8 bp EO pools 21.6-24.7% of reads with an opening
runway (4.9-5.6% of all reads), EO pool2 0.29-0.33%, R3/R4 0.04-0.06%, PhiX ladders none
(apparent hits at read position 59-60 are a CAACAAT in the PhiX genome at base 952). The
junction is the first molecule's end, 1-4 extra bases (mostly A: AT, AA, AAT, ATC, the same
bases seen after the end of ordinary full reads), then the next runway; in R3/R4, P7 then
about 9 bases (A-rich + CAACAAT) then P5. On the 8 bp EO pools about 95% of first units are
empty oligos (runway + tag + P5_tail, no insert) and 92% of second units carry another tag;
on EO pool2 the first unit is a whole oligo. The reads cannot tell template jumping from
joined products. Left as is in 0.4.0 (assigned by the first unit, cut after it); keep
checking new library types. Scripts and per-run output:
`cat_roche/rdb-convert-notes/chimeras_2026-12-13/`.
