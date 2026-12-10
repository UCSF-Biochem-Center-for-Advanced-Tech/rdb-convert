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
| 10x Flex (ABLG01) | TruSeq R1 `ACACTCTTTCCCTACACGACGCTCTTCCGATCT` | GEX: TruSeq R2 `...CACGTCTGAACTCCAGTCAC`; GDO: `...TGGAATTCTCGGGTGCCAAGGAACTCCAGTCAC` | yes (10 bp) |
| Liu V3 dual guide | `CGCGTATCCCTTGGAGAACCACCTTGTTGG` | `GTTTAAGAGCTAAGCTGGAAACAGCCGGCCGC` | none |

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

## Worker strategy

- Work unit: (RDB file, block). Blocks are self-contained, so one file can be
  spread across threads; RDB decode is 2-bit unpacking, not gzip, so reading
  is not the bottleneck.
- Workers classify reads into per-worker, per-sample buffers (about 256 KB),
  and keep per-worker stats merged at the end.
- Output compression is the main cost (about 3 TB of gzip for a full run).
  Compress outside any lock, as BGZF blocks, and write them in (file, block)
  order through a small reorder buffer so reruns are byte-identical.
- To benchmark: libdeflate vs zlib at level 1; buffer memory
  (workers x samples x 256 KB).

## Validation baseline

XOOS demux 1.2.0 with custom designs, 200k reads per library (scratchpad, not durable):
ABLG 95.8% assigned (GEX 91.3%, GDO 4.5%); Liu 94.0% assigned across 9 samples.
Also compare against CAT's i5 counts in each project README.
