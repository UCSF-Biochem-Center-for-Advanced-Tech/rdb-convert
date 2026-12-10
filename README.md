# rdb-convert

Simplex demultiplexer for Illumina-style and custom libraries sequenced on Roche SBX,
built by the UCSF CAT core. Written in Rust.

## Scope

- **In scope:** simplex reads only. Library routing (which library type a read belongs to),
  sample demultiplexing by i5 and/or i7, adapter trimming, and per-project / per-sample output.
- **Out of scope:** SBX-D duplex consensus, RDB decoding and native SBX duplex runs. Those stay
  on Roche XOOS `demux` (`/mnt/analysis/software_shared/roche/containers/xoos-demux_1.2.0.sif`).
  This tool reads FASTQ.

## Licensing note

Implemented clean-room from documentation and observed read structures. Do not copy or translate
code from Roche XOOS: XOOS is under the XOOS Public License, which limits use to data from Roche
instruments. Reusing code from `sbx10x` (CAT's own) is fine.

## Status

- RDB decoding: done. Format notes in `docs/rdb-format.md`.
- Conversion without a sample sheet: done. Every read goes to
  `Undetermined_S0_L{lane}_SBX_001.fastq.gz`, as bcl-convert does with no sample sheet.
- Demultiplexing with a sample sheet: not started. See `docs/design.md`.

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
| `-t, --threads N` | Default: all cores |
| `--max-reads N` | Read at most N reads per RDB (quick tests) |
| `--per-rdb` | Debugging: one FASTQ per RDB, for comparison with XOOS `raw_failed` |

Output is BGZF (block gzip): any gzip reader works, `samtools fqidx` can index it, and files are
byte-identical whatever the thread count. Read names are Roche's own
(`@20261123:SEQ1022:Q1:R3:{cycle}:{cell}`).

Speed: about 1.5 million reads/s on one RDB, limited by reading the file (about 512 MB/s from
`/slow-garfield`); reading several RDBs at once is the next improvement.
