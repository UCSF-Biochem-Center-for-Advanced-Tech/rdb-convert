# Changelog

## 0.4.0 (2026-12-13)

What *full* means changes, and libraries with nothing added at the far end (oligo and amplicon
pools) can keep their own last bases. Following bcl-convert, rdb-convert removes what was added
to make a library sequenceable, splits samples, separates barcodes, and leaves the library
itself intact. Tested on 2M reads from each of the nine SBX runs: no read changes sample
(absent-control and decoy barcodes unchanged); only full/partial labels and trimmed ends move.

### Added
- `{keep:NAME}`, as the only element after `[ins]`: the library's own last bases (an oligo's
  end, an amplicon's reverse primer). Found, the read is full; the sequence stays in the
  insert. A match that only labels the read may be loose: the read ends with it (up to 5
  bases after it) with up to 30% edits. Found inside the read at the strict rate, the read ran
  on into another molecule (on the 8 bp EO pools ~14% of reads reaching a tag's end continue
  into the next oligo's runway): cut right after it. A read showing only the first bases of
  the end is partial: the insert was not seen whole.
- `[keep:i5:N]` (or i7), right before `[ins]`: an index that identifies the read but is part
  of the library (an amplicon's forward primer): matched like any index, written in the insert.
  `keep:` elements are refused with `strands = "both"` and anywhere else in a template.
- Read class *open* (`:open` on read names, `open` in `demux_samples.tsv`, `structures.tsv`
  and `read_lengths.tsv`): the structure has nothing after `[ins]`, so whether the read reached
  the end of the molecule cannot be known. Written whatever `partial_reads` says. Before, such
  reads were labelled full; XOOS calls them partial (`simplex-10x`).
- A 3' adapter that ends the read (up to 5 bases after it) is accepted with up to 30% edits
  (15% along the insert), so damaged adapters at the read end still make full reads without
  a looser search cutting inserts. `full_end_anchored` per sample counts these (0.4-2.5% of
  reads). Full reads +0.1 to +3.0 points (8 bp EO pools most); raising `error_rate_3p` to
  0.22 everywhere instead was tested and rejected: it cut real EO inserts at chance matches.

### Known
- Chimeric reads (two products joined end to start) are neither split nor flagged: 4.9-5.6%
  of reads on the 8 bp EO pools (empty first unit), 0.1% on EO pool2, 0.03-0.04% on R3/R4,
  none on PhiX. See README, Limitations; to watch on new library types.

### Changed
- Full now means the whole insert was seen: the read reaches the 3' adapter or the kept end.
- For EO and PhiX pools, `keep:` templates are the recommended form (EO pool2: 60 -> 72 bp full inserts with the
  oligo end kept; PhiX: forward and reverse primers kept, +39 bp). Full reads under `keep`
  are slightly fewer than with the same sequence as an adapter (EO pool2 43.7 -> 43.1%,
  PhiX 27.8 -> 26.4%): reads ending inside the last bases are now partial.

## 0.3.7 (2026-12-12)

Includes 0.3.6 (not released separately).

Lessons from rerunning all nine SBX runs with 0.3.5. Compared with 0.3.5 on 2M reads from
each run (8 RDBs x 250k), same configs: reads assigned +3.4 to +3.6 (PhiX ladders), +2.5 (R3),
+14.1 (R4 10x Flex), +0.9 (8 bp EO pools), +0.2 (12 bp EO pool2); full reads up in every run.
Absent-control barcodes (EO pool2) gained no reads.

### Added
- Reads starting inside the first 5' constant (SBX reads often begin a few bases into the
  runway): its longest suffix (5+ bases, one edit per 6) is accepted at the read start, when
  it is the only required 5' constant. `clipped_start` per sample.
- `rescue_3p` (`[run]` and per structure, default `true`): reads with no 5' side are placed
  from the 3' adapter and assigned by the index after it, when that index names one sample.
  `five_prime_missing` per sample. The index window between the adapter and P7 may be a
  few bases off its length (SBX insertions and deletions).
- Finer reasons for reads with no 5' side: `ends_in_5p_adapter`, `starts_in_insert`,
  `low_complexity` (and `no_structure` for the rest).
- `index_mismatches` per sample in `demux_samples.tsv`.
- Undetermined reads carry their reason on the read name (`@id:no_index_match`) and, when a
  structure was found, the index windows read and the structure (`1:N:0:{i7}+{i5} st:NAME`).

### Changed
- `index_mismatches` is now the most a sample may get (default 1, at most 2; 3 is refused):
  each sample gets floor((d - 1) / 2) edits, d its distance to the nearest other sample, up
  to that value (one note per project lists the spread), instead of one value for the sheet
  or refusing it. The 8 bp EO pools (12 tags at 1, 12 at 0) with a wider lead (`[lead:0-40]`)
  and 3 edits on the tail constant: 20.5 -> 26.8% (10-27), 19.3 -> 25.1% (11-04), 21.7 ->
  28.5% (11-09). 2 is opt-in: with barcodes absent from the pool it assigned 45-106 junk reads
  per barcode per 2M reads (1-2 at 1), mostly calls resting on one index.
- The dense-slot rule (0.3.6) applies only to samples with two indexes: on single-index
  sheets every call rests on one index by design. Without this 12.5% of EO pool2 12-09
  reads (1-2 mismatches, barcodes 5+ apart, slot chance 6.7%) went to `index_missing`.
  Clipped and rescued reads need an exact index on a dense slot.

### Cost
- About 20% more CPU on runs with many reads lacking a 5' side (R4: 86 -> 103 CPU-s per
  16M reads vs 0.3.6), from searching their 3' end.

## 0.3.6 (2026-12-11)

### Added
- Large sample sheets no longer slow demultiplexing. Every index's edit neighbours are
  precomputed per structure, so a read costs a fixed number of hash lookups instead of an
  edit-distance search per sample. Results are identical (checked byte-for-byte with 14, 64,
  384 and 1,014 samples); windows with N, and tables over 6 M entries, use the per-sample
  search. 6 M CAT02 reads, 32 threads: 1,014 samples 646 -> 55 CPU-s (22.3 -> 4.1 s wall).
- Dense index slots (`[run] max_index_chance`, default 0.05): when more than that share of
  random index windows matches some sample, a call resting on one index needs it exact and a
  match with an edit to another sample does not make a conflict. On CAT02 with 370 decoy
  samples, reads assigned to nonexistent samples fell from 1.76% to 0.05% (one-index reads
  with an edit go to `index_missing` instead). The chance per slot is printed at startup and
  reported in `structures.tsv` (`i5_chance`, `i7_chance`, `i5_exact_alone`, `i7_exact_alone`).

Output for sheets with no dense slot is byte-identical to 0.3.5 (R3, CAT02).

## 0.3.5 (2026-12-10)

### Added
- `trim` per project and per structure, overriding `[run] trim`: one run can write whole reads
  for a single-cell project and trimmed inserts for the rest. Precedence: project, structure
  (or a built-in's default), run, then `true`.
- Built-in structures `TenX_3p`, `TenX_5p` (same template; they differ only inside the
  insert) and `TenX_Flex` (3' adapter small RNA R2 or TruSeq R2, per sample). They default to
  `trim = false`: trimming removes the Read 1 primer single-cell tools use to find the barcode
  (on R3 ABLG01 GEX, morselle wrote 0.2% of trimmed reads as pairs, 75.1% of whole reads).
- `sheet2toml` guesses `TenX_3p` / `TenX_5p` for dual-index sheets with Read 1 = 28 / 26 cycles.
- The git commit is recorded in `--version` and `rdb_convert_info.tsv` (`git_commit`), so
  builds with the same version number can be told apart.
- `--check` shows each sample's `trim`.

### Changed
- README: for single-cell libraries, the cell barcode is at position 0 only when the read has
  no indel at or inside it; single-cell output needs a barcode-aware step that tolerates indels.
- README: `TruSeq_dual` no longer lists 10x kits (use the `TenX_*` structures).

Output for existing configs is byte-identical to 0.3.4 (R3 and CAT02 subsets).

## 0.3.4 (2026-12-10)

### Added
- Indexes directly after the insert, before the 3' adapter: `[ins] [i7:12] {End}`, as in
  native SBX simplex libraries (sample id on each side of the insert). They are placed back
  from the 3' adapter (found whole, as a prefix at the read end, or from a later constant).
  Tested on synthetic reads; output for existing templates is byte-identical (R3, CAT02).

### Changed
- Documentation states that only simplex runs are supported (duplex SBX-D: XOOS `demux`).

## 0.3.3 (2026-12-10)

### Changed
- README rewritten for GitHub: the problem, usage, command-line and TOML reference, example.
- `--check` works before the run exists: a missing `run.input` is noted and the config is
  checked alone; `auto` orientations are shown as undecided.
- `sheet2toml --help` shows its own description.

### Added
- `docs/examples/example.rdb-convert.toml`: a generic two-project example.

## 0.3.2 (2026-12-10)

### Changed
- Read ids of demultiplexed reads end in `:full` or `:partial` (in the name itself, not the
  comment, so aligners keep it). Undetermined reads are unchanged.
- Adapters are treated as landmarks, not evidence; the sample sheet decides:
  - 5' constants allow 30% errors (was 20%);
  - a read whose 5' side lacks one required constant is still parsed, its indexes placed from
    the other constant (which must then match within two thirds of its allowance).
  CAT02 chunk 1: 105.67M reads assigned (was 103.27M). Of the reads these add, 98.6% (30%
  rate) and 98.4% (one landmark) are in the library Illumina puts them in (99.3% for reads
  with both indexes). About 10% more CPU; wall time unchanged when reading is the limit.

### Added
- `demux_debug`: `DUMP=<reason>` writes the reads with that reason to stderr; prints how many
  assigned reads were placed from one 5' constant.

### Not changed, and why
- Both indexes are still read. On CAT02, 0.85% of reads carry indexes of two different
  samples; in 88.5% of these the "wrong" index matches another sample exactly (the sheet's
  indexes are at least 3 edits apart), so the molecules themselves carry a swapped end
  (pooled amplification before sequencing), not read errors. Illumina agrees with i5 in 70%
  and with i7 in 29%, so neither index alone is conclusive; such reads stay Undetermined.

## 0.3.1 (2026-12-10)

### Added
- Raw FASTQ input (`PrimaryAnalysis_*.fastq[.gz]`, a folder of them, or files; device from a
  `device_N` folder, else 0). Demultiplexing only (needs `--config`); one reader per file
  (gzip is sequential) feeding the shared worker pool; output identical at any thread count
  and, for the same reads, identical to RDB input (names included).
- `demux_debug` prints read totals per reason.

### Changed
- `index_required = "unique"` (default): an index that matches no sample no longer blocks
  assignment when the other index identifies the sample on its own; one that matches another
  sample is still a conflict. The 0.3 rule is `unique_strict`.

### Fixed
- Constant matching stopped at the first end within the edit allowance when a read error held
  the distance level for a base, ending adapters up to k bases early and shifting the next
  index out of its search window (CAT02: about 1 in 7 of the reads XOOS assigned and we did not).

## 0.3.0 (2026-12-09)

### Added
- `sheet2toml` takes several sheets, each as `SHEET=STRUCTURE`, into one run TOML;
  `--structure NAME | PROJECT=NAME`; `--run-input` / `--run-output`. The TOML is checked to
  load before it is written, and needs no editing when structures and paths are given.

### Changed
- `auto` index orientation: a project with too few reads in the sample to tell (under 100
  matching either way) gets `as_written` with a warning instead of stopping the run; a real
  conflict still stops it.
- Header comment and "guessed" notes in sheet2toml output only where something was guessed.

## 0.2.0 (2026-12-09)

### Added
- Demultiplexing from a run TOML (`--config`, `--check`): read-structure templates
  (`[lead:A-B]`, `{CONSTANT}`, `({A}|{B})`, `[i5:N]`, `[i7:N]`, `[ins]`, `?`), projects and
  samples; per-sample FASTQ trimmed to the insert with bcl-convert-style index comments;
  untrimmed Undetermined with reasons.
- Full vs partial reads (3' adapter, or at least `min_adapter_overlap` bases of it, reached);
  `partial_reads = include | exclude | separate`.
- `index_required = unique | all | i5 | i7`; index search tolerant of SBX indels at slot edges.
- `strands = "both"`: molecules read from either end via a derived reversed template;
  `reverse_reads = revcomp | as_read`.
- `i5_orientation` / `i7_orientation = "auto"`: decided from the first reads
  (`--orientation-reads`), recorded in `Reports/index_orientation.tsv`.
- Built-in structures: `TruSeq_dual`, `TruSeq_single`, `Nextera_dual`, `TruSeq_smallRNA`, with
  `[i5:*]`/`[i7:*]` lengths from the samples.
- `sheet2toml`: draft a run TOML from a BCL Convert sample sheet (v1 or v2) for review.
- Reports: `Demultiplex_Stats.csv`, `demux_samples.tsv`, `undetermined.tsv`,
  `structures.tsv`, `read_lengths.tsv` (1 bp histograms), `index_orientation.tsv`.
- Multi-reader, in-order pipeline (readers, workers, writers): output byte-identical at any
  thread count; about 15 M reads/s on a full run.
- Examples: `demux_debug` (why reads were not assigned), `compare_fastq`.

### Future
- UMIs and cell barcodes (`[umi:N]`, `[cb:N]`).

## 0.1.0
- RDB to FASTQ conversion, bcl-convert-style naming; RDB block layout and device field fixes.
