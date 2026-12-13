# rdb-convert

Convert and demultiplex **Roche SBX simplex runs** into **bcl-convert-style FASTQ**, for
Illumina-style, native SBX simplex and custom libraries. Written in Rust; built by the UCSF
Center for Advanced Technology (CAT).

> **Simplex runs only.** rdb-convert reads each SBX read on its own. Duplex runs (SBX-D,
> duplex consensus) are not supported; use Roche XOOS `demux` for those.

```
rdb-convert --config run.toml        # RDB run folder in, one FASTQ per sample out
```

- [The problem](#the-problem)
- [What it does](#what-it-does)
- [Install](#install)
- [Quick start](#quick-start)
- [Command-line reference](#command-line-reference)
- [Output](#output)
- [The run TOML](#the-run-toml)
- [Example](#example)
- [How reads are assigned](#how-reads-are-assigned)
- [Performance and validation](#performance-and-validation)
- [Limitations](#limitations)
- [Licensing](#licensing)

## The problem

Many libraries sequenced on Roche SBX were built for Illumina: TruSeq, Nextera, small RNA,
10x Genomics, custom amplicons, often several kinds pooled in one run and indexed with the
same i5/i7 barcodes the core uses on its NovaSeq. To sort such a run by sample you need to
find the indexes in each read, but SBX reads differ from Illumina reads in ways that break the
usual tools:

- **One read covers the whole molecule.** There are no separate index reads. The i5, the
  insert and the i7 are all in the same read, between adapter sequences.
- **Reads can start from either end.** Depending on the library conversion, molecules are
  read from the P5 end, the P7 end, or both.
- **Errors cluster at the start of the read.** The first ~80 bases, where the first adapter
  and index sit, carry many errors, including insertions and deletions.
- **Not every read reaches the far end.** A read that stops inside the insert (*partial*)
  only carries the first index. SBX reads that do reach it often carry 1-4 extra bases
  (mostly A) after it, and some run on into a second molecule.

**What the output keeps.** As with `bcl-convert`, the job is to (1) remove what was added to
make the library sequenceable on this platform, (2) put each project and sample in its own
files, (3) separate out the sample barcodes (UMIs and cell barcodes: not yet), and (4) leave
the library itself, the insert, intact for downstream tools. A converted Illumina library
loses its adapters at both ends; an oligo or amplicon pool, where nothing was added at the
far end, keeps its own last bases and primers (`keep:` in the template).

Roche's XOOS `demux` is built around native SBX adapter designs. It can be bent to some
Illumina libraries with custom designs, but has no single-index simplex design, no
P5-first design and no per-sample 3' adapters, and its output is not what Illumina pipelines
expect. rdb-convert reads the run's RDB files directly, describes each library type with a
short read-structure template, and writes output that drops into existing pipelines as if it
came from `bcl-convert`.

## What it does

- Reads the SBX run's binary RDB files (or raw `PrimaryAnalysis_*.fastq.gz`).
- Without a config: converts every read to one FASTQ, like `bcl-convert` without a sample
  sheet.
- With a run TOML: finds each read's structure, reads its indexes, assigns it to a sample,
  classes it *full*, *partial* or *open*, trims it to the insert and writes
  `<Project>/<Sample>_S<n>_L<lane>_SBX_001.fastq.gz`.
- Built-in structures for TruSeq (dual/single), Nextera and TruSeq small RNA; custom
  structures, including the native SBX simplex layout (sample id on each side of the insert),
  in one line of template text.
- Reads from either end (`strands = "both"`), with output turned to the library's strand.
- Index orientation (as written or reverse-complemented in the sheet) found automatically
  from the reads.
- `sheet2toml` turns BCL Convert sample sheets into a run TOML.
- bcl-convert-style `Reports/` plus detailed demultiplexing reports: why reads were not
  assigned, full/partial counts, 1 bp read-length histograms.
- Fast and deterministic: about 20 million reads/s on a 256-core host; output is
  byte-identical whatever the thread count.

## Install

Needs Rust 1.88 or newer (edition 2024).

```
git clone git@github.com:UCSF-Biochem-Center-for-Advanced-Tech/rdb-convert.git
cd rdb-convert
cargo build --release
# binaries: target/release/rdb-convert, target/release/sheet2toml
```

## Quick start

**1. From BCL Convert sample sheets to a run TOML.** Give each sheet with the built-in
structure of its libraries; several sheets (e.g. one per library type) make one TOML.

```
sheet2toml rna.csv=TruSeq_dual mirna.csv=TruSeq_smallRNA \
  --run-input /data/sbx/RUN_FOLDER --run-output /data/fastq/RUN_FOLDER -o run.toml
```

**2. Check it.** Shows each project's structure and the indexes as they will be searched
for in the reads (deciding `auto` orientations from the run, if it is there).

```
rdb-convert --config run.toml --check
```

**3. Test on a few reads, then run.**

```
rdb-convert --config run.toml -o /tmp/test --max-reads 200000   # quick test
rdb-convert --config run.toml                                    # whole run
```

Other inputs:

```
rdb-convert -o OUT RUN_FOLDER                          # no demultiplexing: all reads to Undetermined
rdb-convert --config run.toml -o OUT RAW_FASTQ_FOLDER  # raw PrimaryAnalysis_*.fastq.gz instead of RDB
```

## Command-line reference

### `rdb-convert [OPTIONS] [INPUTS]...`

`INPUTS`: a run folder (the one holding `capture/` and `*.summary.json`), individual
`PrimaryAnalysis_*.rdb` files, or raw `PrimaryAnalysis_*.fastq[.gz]` files or a folder of them
(raw FASTQ needs `--config`). With `--config`, defaults to the TOML's `run.input`.

| Option | Default | Effect |
|---|---|---|
| `-c, --config FILE` | | Run TOML (structures, projects, samples): demultiplex. Without it, every read goes to `Undetermined_S0_…` |
| `-o, --output-dir DIR` | `run.output` | Output folder; must be empty unless `--force` |
| `--check` | | Check the config, print what it resolves to, and stop. Reads a sample of the run to decide `auto` orientations if the run is there |
| `--orientation-reads N` | 200000 | Reads sampled from the start of the run to decide `auto` index orientations |
| `--force` | | Write into a non-empty output folder, replacing files of the same name |
| `--lane N` | from `*.summary.json` | Lane number in file names |
| `--split-by-device` | | One file per device (GPU): `…_L001_D01_SBX_001.fastq.gz` |
| `--illumina-names` | | Name files `_R1_` like bcl-convert instead of `_SBX_` |
| `--min-length N` | 0 | Drop unassigned (Undetermined) reads shorter than N bases (XOOS uses 50); assigned reads use `min_trimmed_length` in the TOML |
| `--max-reads N` | | Read at most N reads from each input file (quick tests) |
| `--gzip-level N` | 1 | Compression 1-9; 0 writes plain `.fastq` |
| `-t, --threads N` | all cores | Worker threads (classify, format, compress) |
| `--reader-threads N` | 16 | Threads reading input files, each on a different file |
| `--writer-threads N` | 8 | Threads writing output files |
| `--per-rdb` | | Debugging: one FASTQ per input RDB |
| `-V, --version`, `-h, --help` | | |

### `sheet2toml [OPTIONS] SHEETS...`

Builds a run TOML from BCL Convert sample sheets (v1 `[Data]` or v2 `[BCLConvert_Data]`).

| Argument / option | Effect |
|---|---|
| `SHEET` or `SHEET=STRUCTURE` | A sample sheet, optionally with the built-in structure of all its projects. Projects must not repeat across sheets |
| `-s, --structure NAME` | Structure for projects whose sheet names none |
| `-s, --structure PROJECT=NAME` | Structure for one project (repeatable; overrides the sheet's) |
| `--run-input DIR` | `[run] input` |
| `--run-output DIR` | `[run] output` |
| `-o, --output FILE` | Write here instead of standard output (refuses to overwrite) |

- Projects come from `Sample_Project`; repeated lane rows are merged; Sample_IDs are made
  file-name safe (the original kept as `name`).
- With no structure given, one is guessed from the indexes and `AdapterRead1` and marked
  `# guessed: check`.
- Index orientations are written as `auto`.
- The TOML is checked to load before it is written. With every structure and both run paths
  given, it runs as written.

## Output

```
OUT/
  Smith_RNA/
    Liver_1_S1_L001_SBX_001.fastq.gz
    Liver_2_S2_L001_SBX_001.fastq.gz
  Lee_Amplicons/
    Guide_A_S4_L001_SBX_001.fastq.gz
    partial/Guide_A_S4_L001_SBX_001.fastq.gz      # only with partial_reads = "separate"
  Undetermined_S0_L001_SBX_001.fastq.gz           # unassigned reads, untrimmed
  Reports/
    Demultiplex_Stats.csv     bcl-convert columns
    fastq_list.csv            bcl-convert columns
    demux_samples.tsv         per sample: reads, full/partial/open, written, index
                              mismatches, which index assigned the read, 3' adapter seen,
                              mean insert, reads full only by the end rule
    undetermined.tsv          unassigned reads by reason
    structures.tsv            reads per structure, full/partial/open, lead-length histogram,
                              chance index matches per slot and whether the slot is dense
    read_lengths.tsv          1 bp length histograms: raw and trimmed, full/partial/open
    index_orientation.tsv     how `auto` orientations were decided
    rdb_inputs.tsv            each input file: device, chunk, reads
    rdb_convert_info.tsv      run, software versions, lane and its source, options
    rdb-convert.toml          copy of the config
```

File names follow bcl-convert (`{Sample}_S{n}_L{lane:03}_…_001.fastq.gz`) with `SBX` where
Illumina has `R1`, so they are not mistaken for Illumina data while sample, S number and lane
parse the usual way (`--illumina-names` gives `R1`). Files are BGZF (block gzip): any gzip
reader works and `samtools fqidx` can index them.

**Read names.** Roche's read id, with `:full`, `:partial` or `:open` added to demultiplexed reads, and
the observed indexes as a bcl-convert-style comment (`N` for an index the read did not reach):

```
@20261123:SEQ1022:Q1:R3:0:01kvQm:full 1:N:0:GTCACGGGTG+TGTTATCGTT
@20261123:SEQ1022:Q1:R3:0:00000W:partial 1:N:0:N+TGTTATCGTT
```

The class is part of the id (before the space), so aligners keep it in the BAM read name.

- *Full*: the whole insert was seen. The read reaches the 3' adapter, or, for a library with
  nothing added at its far end, the insert's own known last bases (`{keep:NAME}`).
- *Partial*: the read stops inside the insert (it may have been assigned on the index at the
  start of the read alone).
- *Open*: the structure has nothing after `[ins]`, so whether the read reached the end of
  the molecule cannot be known. Open reads are always written (`partial_reads` does not
  apply). XOOS calls every read of such a design (`simplex-10x`) partial.

With raw FASTQ input, the original first word of the name is kept and the same suffix added.

## The run TOML

One TOML per run, with four sections. Generate it with `sheet2toml`, or write it by hand.

### `[run]`

| Key | Default | Meaning |
|---|---|---|
| `input` | | Run folder (or give it on the command line) |
| `output` | | Output folder (or `-o`) |
| `lane` | from `*.summary.json` | Lane number in file names |
| `min_trimmed_length` | 0 | Drop assigned reads shorter than this after trimming |
| `trim` | `true` | `false` writes whole reads instead of the insert. Default for every project; a structure's or project's own `trim` (or a 10x built-in's `false`) wins |
| `partial_reads` | `"include"` | `include` (with the full reads), `exclude` (counted, not written), `separate` (`<Project>/partial/`) |
| `min_adapter_overlap` | 6 | Bases of the 3' adapter needed at the end of a read to call it full (not for `{keep:NAME}`: there the whole sequence must be seen) |
| `max_index_chance` | 0.05 | An index slot is *dense* when more than this share of random windows lies within some sample's allowance (large sheets, short indexes). On a dense slot a call resting on one of a sample's two indexes needs it exact. `1.0` turns this off |
| `rescue_3p` | `true` | Reads with no 5' side (they start inside the insert) are assigned by an index after the 3' adapter, e.g. i7. Default for every structure |

### `[constants]`

Named adapter sequences used in templates, `NAME = "ACGT…"` (6-64 bases). Built in:

| Name | Sequence |
|---|---|
| `P5` | `AATGATACGGCGACCACCGAGATCTACAC` |
| `P7rc` | `ATCTCGTATGCCGTCTTCTGCTTG` |
| `TruSeqR1` | `ACACTCTTTCCCTACACGACGCTCTTCCGATCT` |
| `TruSeqR2` | `AGATCGGAAGAGCACACGTCTGAACTCCAGTCAC` |
| `TruSeq_P5R1` | `AATGATACGGCGACCACCGAGATCTACACTCTTTCCCTACACGACGCTCTTCCGATCT` |
| `NexteraR1` | `TCGTCGGCAGCGTCAGATGTGTATAAGAGACAG` |
| `Nextera_3p` | `CTGTCTCTTATACACATCTCCGAGCCCACGAGAC` |
| `SmallRNA_5p` | `GTTCAGAGTTCTACAGTCCGACGATC` |
| `SmallRNA_R2` | `TGGAATTCTCGGGTGCCAAGGAACTCCAGTCAC` |

### `[structures.NAME]`

A read structure: the elements of a molecule in the order they are read, as a template.

| Element | Meaning |
|---|---|
| `[lead:A-B]` | A to B bases of anything before the first constant (SBX reads start with a short runway). First element only |
| `{NAME}` | A constant; edits allowed from the error rates below |
| `{NAME~K}` | A constant with exactly K edits allowed |
| `{NAME}?` | An optional constant (a read may end before it) |
| `({A}\|{B})` | One of several constants (e.g. libraries with different 3' adapters) |
| `[i5:N]`, `[i7:N]` | An index of N bases (4-24); `[i5:*]` takes the project's index length |
| `[ins]` | The insert: what is written to the FASTQ. Exactly one |
| `[keep:i5:N]` | Right before `[ins]` only: an index that identifies the read but is part of the library (an amplicon's forward primer). Matched like any index; written as part of the insert |
| `{keep:NAME}` | As the only element after `[ins]`: the library's own last bases (an oligo's end, an amplicon's reverse primer), found to call the read full but written as part of the insert. `?` and `~K` work as usual. Not with `strands = "both"` |

Elements before `[ins]` are the 5' side (found in narrow windows from the read start). After
`[ins]` comes the 3' adapter (searched along the insert), optionally preceded by indexes that
sit directly against the insert; those are placed back from the adapter. Examples:

```
[lead:0-10] {P5} [i5:10] {TruSeqR1} [ins] {TruSeqR2} [i7:10] {P7rc}?   # Illumina dual index
[lead:0-10] {Start} [i5:12] [ins] [i7:12] {End}?                       # native SBX simplex
```

Oligo and amplicon pools, where nothing was added at the far end:

```
[lead:0-10] {EO_runway} [i5:12] [ins] {keep:Template_end}?             # EO oligos, 12 bp tag
[lead:0-10] {Runway~1} [keep:i5:12] [ins] {keep:PhiX_end}?             # PhiX amplicons
[lead:0-10] {Runway} [i5:8] [ins]                                      # far end unknown: open
```

For a native SBX simplex library, define the start and end adapters in `[constants]` and
give each sample's sample id as `i5` (start side) and `i7` (end side, as it appears in the
read).

| Key | Default | Meaning |
|---|---|---|
| `template` | | The template; may be left out to change only the settings of a built-in |
| `strands` | `"forward"` | `forward`: reads start at the template's first element. `both`: molecules may also be read from the other end (the template reversed, constants reverse-complemented) |
| `reverse_reads` | `"revcomp"` | Reads from the other end are written on the template's strand (`revcomp`) or as read (`as_read`) |
| `error_rate_5p` | 0.3 | Edits allowed in 5' constants, as a share of their length |
| `error_rate_3p` | 0.15 | Edits allowed in 3' constants |
| `min_adapter_overlap` | `[run]` value | Per structure |
| `trim` | `[run]` value (10x built-ins: `false`) | Per structure |
| `rescue_3p` | `[run]` value | Per structure. Rescued 10x reads have no cell barcode (it sits at the lost 5' end): harmless to single-cell tools, but `false` keeps them out of the sample files |

Built-in structures, usable by name without a `[structures]` entry (a `[structures.NAME]`
entry with the same name replaces one, or without `template` only changes its settings).
Named by adapter family, so DNA and RNA kits and Illumina single- and paired-end libraries
share them:

| Name | Template | Kits |
|---|---|---|
| `TruSeq_dual` | `[lead:0-10] {P5} [i5:*] {TruSeqR1} [ins] {TruSeqR2} [i7:*] {P7rc}?` | TruSeq DNA/RNA UD, xGen UDI |
| `TruSeq_single` | `[lead:0-10] {TruSeq_P5R1} [ins] {TruSeqR2} [i7:*] {P7rc}?` | TruSeq LT (i7 only) |
| `Nextera_dual` | `[lead:0-10] {P5} [i5:*] {NexteraR1} [ins] {Nextera_3p} [i7:*] {P7rc}?` | Nextera XT, Illumina DNA Prep, Illumina Stranded mRNA/Total RNA |
| `TruSeq_smallRNA` | `[lead:0-10] {P5} {SmallRNA_5p} [ins] {SmallRNA_R2} [i7:*] {P7rc}?` | TruSeq Small RNA |
| `TenX_3p` | `[lead:0-10] {P5} [i5:*] {TruSeqR1} [ins] {TruSeqR2} [i7:*] {P7rc}?` | 10x 3' GEX, Multiome GEX, 3' Feature Barcode / CRISPR |
| `TenX_5p` | same as `TenX_3p` | 10x 5' GEX, V(D)J, 5' Feature Barcode |
| `TenX_Flex` | `[lead:0-10] {P5} [i5:*] {TruSeqR1} [ins] ({SmallRNA_R2}\|{TruSeqR2}) [i7:*] {P7rc}?` | 10x Flex v2: GEX ends in small RNA R2, Feature Barcode / guide (GDO) in TruSeq R2; set each sample's `adapter_3p` |

The 10x structures write **whole reads** (`trim = false`): single-cell tools find the cell
barcode from the Read 1 primer or a fixed position, both lost or shifted by trimming. Set
`trim = true` on the project (or the structure) to write the insert instead. `TenX_3p` and
`TenX_5p` differ only inside the insert (3': cell barcode 16 + UMI 12; 5': cell barcode 16 +
UMI 10 + template-switch oligo), which is not parsed yet. `sheet2toml` picks `TenX_3p` for a
dual-index sheet with Read 1 = 28 cycles and `TenX_5p` for 26; use `TenX_Flex` by hand.

### `[projects.NAME]`

A project (output folder) and its samples. All samples of a project share one structure.

| Key | Default | Meaning |
|---|---|---|
| `structure` | | A `[structures]` name or a built-in |
| `i5_orientation`, `i7_orientation` | `"as_written"` | How the sheet writes each index relative to the read: `as_written`, `revcomp`, or `auto` (decided from the first `--orientation-reads` reads; needs 100+ matching reads and 5x the other way, else it stops and asks) |
| `index_mismatches` | 1 | Most edits allowed per index (insertions and deletions included), 0-2. Each sample gets the most its sheet allows up to this (see below). 2 only when set |
| `index_required` | `"unique"` | `unique`: one index that identifies the sample on its own is enough; an index matching no sample is ignored; one matching another sample is a conflict. `unique_strict`: every index read must match. `all`: every index the sample has must be read and match. `i5` / `i7`: only that index is used |
| `partial_reads` | `[run]` value | Per project |
| `trim` | structure's value | Per project, e.g. whole reads for a 10x project and trimmed inserts for the rest of the run |
| `samples` | | List of `{ id, name?, i5?, i7?, adapter_3p? }` |

Sample fields: `id` (file name), `name` (reported; defaults to `id`), `i5` / `i7` (as in the
sample sheet; at least one), `adapter_3p` (the constant this sample's 3' adapter should be,
when the template allows several: reads with another are counted in `demux_samples.tsv`).

Each sample gets floor((d - 1) / 2) edits per index, at most `index_mismatches` (default 1):
d is its distance to the nearest other sample of the structure (the larger over the index
slots they share). So a read of either sample with that many errors never comes closer to the
other. One close pair no longer forces the whole sheet down: on the 8 bp EO pools 12 tags get
1 and the 12 with a neighbour 2 edits away get 0. A note lists the spread per project, and
`demux_samples.tsv` has each sample's value. Identical indexes are refused.

2 is allowed but must be set: then a damaged or junk index window within 2 edits of a lone,
distinct barcode is assigned to it. Measured with barcodes absent from the pool (2M reads):
45-106 junk reads per barcode at 2 against 1-2 at 1, mostly calls resting on one index
(3'-rescued reads, which have only i7). Gains at 2: R4 +0.9, R3 +0.5, PhiX ladders +0.5,
EO pool2 +2.2 points, of which roughly 1%, 2%, (not measured) and 8% junk.

## Example

[`docs/examples/example.rdb-convert.toml`](docs/examples/example.rdb-convert.toml): a dual-index
RNA project on a built-in structure read from either end, single-index amplicons on a
custom structure, and an oligo pool that keeps its own last bases.

```toml
[run]
input  = "/data/sbx/20261201_SEQ0001_Q1_R1"          # run folder (holds capture/)
output = "/data/fastq/20261201_SEQ0001_Q1_R1"        # must be empty (or use --force)
min_trimmed_length = 50       # drop assigned reads shorter than this after trimming
partial_reads = "include"     # include | exclude | separate

# Extra constants. P5, P7rc, TruSeqR1, TruSeqR2, SmallRNA_R2, NexteraR1, Nextera_3p,
# TruSeq_P5R1 and SmallRNA_5p are built in.
[constants]
Amp_R1 = "CGCGTATCCCTTGGAGAACCACCTTGTTGG"
Amp_3p = "GTTTAAGAGCTAAGCTGGAAACAGCCGGCCGC"
Runway = "CAACAAT"
Oligo_end = "GCGATAAAACTC"

# A built-in structure, adjusted: molecules may be read from either end.
[structures.TruSeq_dual]
strands = "both"

# A custom structure: P5, an 8 bp i5, a custom primer, the insert, an optional 3' adapter.
[structures.Amplicon_i5]
template = "[lead:0-10] {P5} [i5:8] {Amp_R1} [ins] {Amp_3p}?"

# An oligo pool: nothing is added at the far end, so the oligo's own last bases are found
# (full = the read reached them) but kept in the insert. The 12 bp tag is removed.
[structures.Oligo_pool]
template = "[lead:0-10] {Runway~1} [i5:12] [ins] {keep:Oligo_end}?"

# Dual-index RNA libraries (TruSeq UD-style indexes).
[projects.Smith_RNA]
structure = "TruSeq_dual"
i5_orientation = "auto"       # decided from the first reads of the run
i7_orientation = "auto"
index_mismatches = 1
samples = [
  { id = "Liver_1", i5 = "AGCGCTAGTC", i7 = "CCGCGGTTAG" },
  { id = "Liver_2", i5 = "GATATCGAGT", i7 = "TTATAACCTG" },
  { id = "Kidney_1", name = "Kidney 1", i5 = "CGCAGACGAA", i7 = "GGACTTGGTA" },
]

# Single-index amplicons: i5 only, partial reads written to their own files.
[projects.Lee_Amplicons]
structure = "Amplicon_i5"
i5_orientation = "as_written"
partial_reads = "separate"
samples = [
  { id = "Guide_A", i5 = "TCGCCTTA" },
  { id = "Guide_B", i5 = "CTAGTACG" },
  { id = "Guide_C", i5 = "TTCTGCCT" },
]

# Synthetic oligos tagged with 12 bp barcodes.
[projects.Oligo_test]
structure = "Oligo_pool"
i5_orientation = "as_written"
samples = [
  { id = "Oligo_01", i5 = "ACGTCAGTGCAT" },
  { id = "Oligo_02", i5 = "TGCAGTCAACGT" },
]
```

`rdb-convert --config docs/examples/example.rdb-convert.toml --check` prints:

```
structure TruSeq_dual: [lead:0-10] {P5} [i5:10] {TruSeqR1} [ins] {TruSeqR2} [i7:10] {P7rc}?
  read from the other end: [lead:0-10] {rc:P7rc} [i7:10] {rc:TruSeqR2} [ins] {rc:TruSeqR1} [i5:10] {rc:P5}  (written Revcomp)
structure Amplicon_i5: [lead:0-10] {P5} [i5:8] {Amp_R1} [ins] {Amp_3p}?
project Smith_RNA: i5 auto -> undecided, i7 auto -> undecided
project Lee_Amplicons: i5 as_written, i7 -
S1   Smith_RNA    Liver_1    TruSeq_dual  i5 AGCGCTAGTC -> AGCGCTAGTC i7 CCGCGGTTAG -> CCGCGGTTAG Unique mm=1 partial=Include
...
```

A real configuration with per-sample 3' adapters (10x Flex GEX and GDO libraries, plus an
i5-only CRISPR screen on one run):
[`docs/examples/20261123_SEQ1022_Q1_R3.rdb-convert.toml`](docs/examples/20261123_SEQ1022_Q1_R3.rdb-convert.toml).

## How reads are assigned

1. **Structure.** Each read is matched against every structure (and its reverse, with
   `strands = "both"`): the 5' constants in narrow windows from the read start, allowing
   insertions and deletions. Adapters are treated as landmarks, not evidence: if one required
   5' constant is damaged beyond recognition, the indexes are placed from the other (which
   must then match more closely). The structure with the fewest edits wins.

   **Reads starting inside the first constant.** SBX reads often begin a few bases into the
   runway. When the 5' side has a single required constant (runway-anchored designs such as
   the EO and PhiX amplicon pools), its longest suffix of at least 5 bases is looked for at
   the very start of the read (one edit per 6 bases); the index after it then decides
   (`clipped_start` in `demux_samples.tsv`). PhiX ladders: +3.4 to +3.6% of reads assigned,
   spread across amplicons as before.

   **Reads with no 5' side** (they start inside the insert): the 3' adapter is searched for
   anywhere in the read and the index after it (i7) assigns the read, provided that index
   names one sample on its own (`rescue_3p`; `five_prime_missing` in `demux_samples.tsv`).
   The insert is written from the read start. 10x Flex R4: +14.1% of reads, split between
   the GEX and guide libraries like the rest.

   Both are weak placements: on a dense slot they need an exact index.
2. **Indexes.** The index slots between constants are compared with every sample's indexes,
   by edit distance, within `index_mismatches`. Every index's edit neighbours are
   precomputed, so a read costs the same few lookups whether the sheet has 10 samples or
   1,000 (identical results to searching sample by sample, which is used for windows with N
   and for tables that would be too large).
3. **Sample.** With the default `unique` rule, an index that identifies one sample on its own
   assigns the read; an index matching no sample (a sequencing error) is ignored; indexes
   naming two different samples are a conflict and the read goes to Undetermined. Conflicts
   are real: on a pooled run they are mostly molecules carrying a swapped end (as with
   Illumina index hopping, from amplifying pooled libraries), not misread indexes, so neither
   index alone can be trusted.

   **Large sheets.** The more samples, the more often a damaged index lands within one edit
   of *some* sample by chance. rdb-convert estimates this per index slot at startup (share
   of random windows matching a sample, printed and in `structures.tsv`). Above
   `max_index_chance` (5%) the slot is *dense*: a call resting on that index alone needs it
   exact, and a match with an edit to another sample no longer counts as a conflict; both
   indexes agreeing may still each carry an edit. Measured on CAT02 with 370 added decoy
   samples (10% chance), reads put in a nonexistent sample fell from 1.76% to 0.05% and
   conflicts from 85,149 to 19,020; the price is the one-index reads with an edit (there
   about 92% right), which go to Undetermined as `index_missing`. Typical sheets (CAT02's 14
   libraries: 0.4%; R3's Liu i5-only set: 3.4%) are not dense and unchanged.
4. **Full, partial or open, and trimming.** A match that cuts the read must be exact enough
   to place the cut; one that only labels the read may be looser.
   - **3' adapter** (`{NAME}`): searched along the insert at `error_rate_3p` (15%); found,
     the read is *full* and cut where the adapter starts. Failing that, the whole adapter
     ending the read (followed by at most 5 bases) with up to 30% edits; then a prefix of at
     least `min_adapter_overlap` bases at the very end; then a later constant (P7). A looser
     search along the whole insert was tried and rejected: at 22% it cut real EO inserts at
     chance matches. Not found: *partial*, kept to the end of the read.
   - **Kept end** (`{keep:NAME}`): the read ends with it (at most 5 bases after it, up to 30%
     edits): *full*, nothing cut. Found inside the read at the strict rate: the read ran on
     into another molecule (SBX chimeras: oligo end, a few bases, the next runway): *full*,
     cut right after it. Otherwise *partial*, including a read that shows only the first
     bases of the end: the insert was not seen whole.
   - **Nothing after `[ins]`**: *open*.
   `full_end_anchored` in `demux_samples.tsv` counts reads full only through the looser end
   rule (0.4-2.5% of reads on the nine test runs).
5. **Why not assigned.** Every Undetermined read gets a reason (`undetermined.tsv`, and on
   the read name in `Undetermined_*.fastq.gz`: `@id:no_index_match 1:N:0:{i7}+{i5} st:NAME`,
   with the index windows read when a structure was found).
   No 5' side found is split by what the read looks like: `ends_in_5p_adapter` (the first
   5' constant is there but the read ends before the insert), `starts_in_insert` (a 3'
   adapter but no sample from the index after it), `low_complexity` (homopolymer of 15+,
   one base 60%+, or A+T / C+G 90%+), else `no_structure`. Then ambiguous structure, index
   missing, no index match, index conflict, or two samples matching equally well.

## Performance and validation

- **Speed:** a 24-billion-read run (2.8 TB of RDB) in 20 minutes on a 256-core host, about
  20 million reads/s, 7.6 GB of memory. Raw FASTQ input is limited by gzip decoding, one
  thread per input file. Index matching does not slow with sheet size: 6 M CAT02 reads took
  49-57 CPU-seconds with 14, 64, 384 or 1,014 samples (before 0.3.6: 52 to 646).
- **Against XOOS demux** (custom designs): validated on seven runs; on a 120-million-read 10x
  Multiome subset, per-library counts within 1% of XOOS, with 0.05% of reads put in different
  libraries.
- **Against Illumina:** the same libraries sequenced on Illumina give a truth set (cell
  barcode + UMI identify the molecule). Reads assigned on both indexes are 99.3% in the right
  library; reads assigned on one index, or recovered from damaged adapters, 98.1-98.6%.

Details in [`docs/design.md`](docs/design.md); RDB format notes in
[`docs/rdb-format.md`](docs/rdb-format.md); changes in [`CHANGELOG.md`](CHANGELOG.md).

## Limitations

- **Simplex runs only.** Duplex runs (SBX-D, duplex consensus) are not supported; use Roche
  XOOS `demux`.
- **Native SBX simplex libraries** are supported by the template language (tested on
  synthetic reads) but not yet validated on a real run.
- **No UMI or cell-barcode extraction yet** (`[umi:N]`, `[cb:N]` in templates are planned).
  Cell barcodes and UMIs stay in the insert. For single-cell libraries (e.g. 10x), the trim
  is exact, but the barcode is at position 0 only when the read has no insertion or deletion
  at the primer–barcode junction or inside the barcode, which is common in SBX reads. On a
  10x Multiome GEX library, at most 28% of full reads had a whitelist barcode (within one
  mismatch) at position 0. Cell Ranger and similar tools correct substitutions, not indels,
  so single-cell output needs a barcode-aware step that tolerates indels (e.g. morselle).
- Combinatorial sheets (samples sharing an index) need reads that reach both indexes;
  partial reads of such samples go to Undetermined.
- **Chimeric reads are not split or flagged** (to watch on new library types). Some SBX reads
  are two products joined end to start: the first molecule's end, 1-4 extra bases (mostly A),
  then a second runway, tag and insert. The read is assigned by the first unit and, when the
  first unit's end is found, cut after it; the second unit is dropped. Measured on 500k raw
  reads per run (2026-12-13): 8 bp EO pools 4.9-5.6% of all reads (the first unit is almost
  always an empty oligo, runway + tag + end, so the written read is just the end; the second
  unit has another tag in 92%); 12 bp EO pool2 0.1%; converted Illumina libraries (R3, R4)
  0.03-0.04%; PhiX amplicons none. Look for them on each new library type (a second runway or
  P5 well after the read start); splitting them into their own reads is possible if they
  matter.

## Licensing

Apache-2.0 (see [`LICENSE`](LICENSE)).

rdb-convert is a clean-room implementation, written from documentation and observed read
structures. It contains no code from Roche XOOS, which is under the XOOS Public License
(limited to data from Roche instruments). Contributors: do not copy or translate XOOS code.
