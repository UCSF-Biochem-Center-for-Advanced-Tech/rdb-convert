# rdb-convert

Simplex demultiplexer for Illumina-style and custom libraries sequenced on Roche SBX,
built by the UCSF CAT core. Written in Rust.

## Scope

- **In scope:** simplex reads only. Library routing (which library type a read belongs to),
  sample demultiplexing by i5 and/or i7, adapter trimming, and per-project / per-sample output.
- **Input:** the run's RDB files (`capture/device_*/main/PrimaryAnalysis_*.rdb`), read directly.
- **Out of scope:** SBX-D duplex consensus and native SBX duplex runs. Those stay on Roche XOOS
  `demux` (`/mnt/analysis/software_shared/roche/containers/xoos-demux_1.2.0.sif`).

## Licensing note

Implemented clean-room from documentation and observed read structures. Do not copy or translate
code from Roche XOOS: XOOS is under the XOOS Public License, which limits use to data from Roche
instruments. Reusing code from `sbx10x` (CAT's own) is fine.

## Status

- RDB decoding: done. Format notes in `docs/rdb-format.md`.
- Conversion without a sample sheet: done. Every read goes to
  `Undetermined_S0_L{lane}_SBX_001.fastq.gz`, as bcl-convert does with no sample sheet.
- Version 0.3.0; see `CHANGELOG.md`.
- Demultiplexing: a run TOML (`--config`) gives read structures, projects
  and samples. Reads are matched to a structure, indexes read between constants (tolerating
  SBX insertions/deletions), assigned, classed full or partial, and trimmed to the insert.
  Reads from either end (`strands = "both"`), automatic index orientation, built-in
  structures, and `sheet2toml` for BCL Convert sample sheets.
  Example: `docs/examples/20261123_SEQ1022_Q1_R3.rdb-convert.toml`. Future: UMIs and cell
  barcodes (`[umi:N]`, `[cb:N]` in templates).

## Demultiplexing

```
rdb-convert --config run.toml --check          # validate and show resolved indexes
rdb-convert --config run.toml                  # input/output from [run], or give them here
rdb-convert --config run.toml -o OUT --max-reads 200000 RUN_FOLDER   # quick test
rdb-convert --config run.toml -o OUT RAW_FASTQ_FOLDER   # raw PrimaryAnalysis_*.fastq.gz
```

Output: `<Project>/<Sample_ID>_S<n>_L<lane>_SBX_001.fastq.gz` per sample (insert only; the read
id ends in `:full` or `:partial`, so aligners keep it in the read name; the observed indexes
follow as a bcl-convert-style `1:N:0:<i7>+<i5>` comment, `N` for one not reached), untrimmed
`Undetermined_S0_...` for the rest, and in `Reports/`: `Demultiplex_Stats.csv` (bcl-convert
columns), `demux_samples.tsv` (full/partial, index mismatches, which index assigned the read,
3' adapter agreement, mean insert, reads from the other end), `undetermined.tsv` (why reads were not assigned),
`structures.tsv` (reads per structure, full/partial, lead-length histogram), `read_lengths.tsv`
(1 bp length histograms per sample: raw and trimmed, full and partial, plus Undetermined raw;
counts every classified read before length filters; zero-count lengths omitted), and a copy of the
config.

From BCL Convert sample sheets (v1 `[Data]` or v2 `[BCLConvert_Data]`), build the run TOML.
Give each sheet with its built-in structure; several sheets (e.g. one per library type) make
one TOML:

```
sheet2toml rna.csv=TruSeq_dual mirna.csv=TruSeq_smallRNA \
  --run-input RUN_FOLDER --run-output OUT_FOLDER -o run.toml
rdb-convert --config run.toml
```

- Projects come from `Sample_Project` and must not repeat across sheets; repeated lane rows
  are merged; Sample_IDs are made file-name safe (the original kept as `name`).
- `--structure NAME` sets the structure for sheets that name none; `--structure PROJECT=NAME`
  sets one project. Without any, the structure is guessed from the indexes and `AdapterRead1`
  and marked `# guessed: check`.
- Index orientations are `auto`. A project with too few reads in the sample to tell gets
  `as_written` with a warning (and a note in `Reports/index_orientation.tsv`).
- The TOML is checked to load before it is written (e.g. a dual-index structure for an i7-only
  sheet is refused). With every structure and both run paths given, it runs as written.

Built-in structures, usable by name without a `[structures]` entry; `[i5:*]`/`[i7:*]` take the
project's index lengths. Named by adapter family, so DNA and RNA kits and Illumina single- and
paired-end libraries share them (an SBX read spans the whole molecule):

| Name | Template | Kits |
|---|---|---|
| `TruSeq_dual` | `[lead:0-10] {P5} [i5:*] {TruSeqR1} [ins] {TruSeqR2} [i7:*] {P7rc}?` | TruSeq DNA/RNA UD, xGen UDI |
| `TruSeq_single` | `[lead:0-10] {TruSeq_P5R1} [ins] {TruSeqR2} [i7:*] {P7rc}?` | TruSeq LT (i7 only) |
| `Nextera_dual` | `[lead:0-10] {P5} [i5:*] {NexteraR1} [ins] {Nextera_3p} [i7:*] {P7rc}?` | Nextera XT, Illumina DNA Prep, Illumina Stranded mRNA/Total RNA |
| `TruSeq_smallRNA` | `[lead:0-10] {P5} {SmallRNA_5p} [ins] {SmallRNA_R2} [i7:*] {P7rc}?` | TruSeq Small RNA |

A `[structures.NAME]` entry with the same name replaces a built-in (or, without `template`,
only changes its settings, e.g. `strands = "both"`).

Key settings (see the example for the rest):

| Setting | Where | Meaning |
|---|---|---|
| `template` | structure | read structure, e.g. `[lead:0-10] {P5} [i5:10] {TruSeqR1} [ins] ({TruSeqR2}\|{SmallRNA_R2}) [i7:10] {P7rc}?` |
| `error_rate_5p` / `error_rate_3p` | structure | edits allowed in constants, share of length (default 0.3 / 0.15); `{NAME~K}` sets one. Constants are landmarks: when one required 5' constant is not found, the indexes are placed from the other (which must then match within two thirds of its allowance) |
| `min_adapter_overlap` | run, structure | adapter bases needed at the read end to call it full (default 6) |
| `strands` | structure | `forward` (default): reads start at the template's first element. `both`: molecules may be read from either end; the reversed template (order reversed, constants reverse-complemented, lead kept first) is matched too |
| `reverse_reads` | structure | for reads from the other end: `revcomp` (default, written on the template's strand, header indexes too) or `as_read` |
| `i5_orientation`, `i7_orientation` | project | how the sheet writes each index relative to the read: `as_written`, `revcomp`, or `auto` (decided from the first `--orientation-reads` reads, default 200k: needs 100+ matching reads and 5x the other way, else stops and asks; the decision and counts go to `Reports/index_orientation.tsv`) |
| `index_mismatches` | project | edits allowed per index (default 1) |
| `index_required` | project | `unique` (default: one index that identifies the sample alone is enough; an index matching no sample is ignored, one matching another sample is a conflict), `unique_strict` (every index read must match), `all`, `i5`, `i7` |
| `partial_reads` | run, project | `include` (default), `exclude` (counted only), `separate` (`<Project>/partial/`) |
| `min_trimmed_length`, `trim` | run | drop assigned reads shorter than this after trimming; `trim = false` keeps whole reads |

## Usage

```
cargo build --release
./target/release/rdb-convert -o out/ /path/to/<run folder>
```

The input is a run folder (the one holding `capture/` and `*.summary.json`) or individual
`PrimaryAnalysis_*.rdb` files from one. The output folder must be empty unless `--force`.

```
out/
  Undetermined_S0_L001_SBX_001.fastq.gz
  Reports/
    Demultiplex_Stats.csv     bcl-convert columns
    fastq_list.csv            bcl-convert columns (Read2File empty)
    rdb_inputs.tsv            each RDB: device, chunk, output file, blocks, reads written/dropped
    rdb_convert_info.tsv      run name, RDB software version, lane and where it came from, options
```

File names follow bcl-convert (`{Sample}_S{n}_L{lane:03}_..._001.fastq.gz`) but with `SBX` where
Illumina has `R1`, so the files are not mistaken for Illumina data while the sample, S number
and lane parse the usual way.

| Option | Effect |
|---|---|
| `--lane N` | Lane for file names. Default: from the run's `*.summary.json` (sensor-module lane). |
| `--split-by-device` | One file per GPU device: `..._L001_D01_SBX_001.fastq.gz` |
| `--illumina-names` | `_R1_` instead of `_SBX_` |
| `--min-length N` | Drop reads shorter than N bp (XOOS uses 50). Default keeps all. |
| `--gzip-level N` | 1-9, default 1; 0 writes plain FASTQ |
| `-t, --threads N` | Workers that format and compress (default: all cores) |
| `--reader-threads N` | Parallel block reads (default 16) |
| `--writer-threads N` | Output writers (default 8) |
| `--max-reads N` | Read at most N reads per RDB (quick tests) |
| `--per-rdb` | Debugging: one FASTQ per RDB, for comparison with XOOS `raw_failed` |

Output is BGZF (block gzip): any gzip reader works, `samtools fqidx` can index it, and files are
byte-identical whatever the thread count. Read names are Roche's own
(`@20261123:SEQ1022:Q1:R3:{cycle}:{cell}`), plus `:full` / `:partial` on demultiplexed reads
(e.g. `@20261123:SEQ1022:Q1:R3:0:00000W:partial 1:N:0:N+TGTTATCGTT`). With raw FASTQ input,
the original first word is kept and the same suffix added. Full = the read reaches the 3'
adapter, so the whole insert is present; partial = it stops inside the insert, and was
assigned on the index at the start of the read alone.

Speed (256-core host, RDBs on `/slow-garfield`): a 24-billion-read run (2.8 TB of RDB) in
20 minutes, about 20 million reads/s, 7.6 GB of memory. See `docs/design.md` for the pipeline
and for validation against XOOS on seven runs.
