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

- `rdb-convert`: converts RDB files to FASTQ, one output per input RDB (every read, or only reads of at least `--min-length` bp). Format notes in
  `docs/rdb-format.md`.
- Demultiplexing: not started. See `docs/design.md`.

```
cargo build --release
./target/release/rdb-convert -o out/ [--min-length 50] [--gzip-level 1] [--max-reads 20000] PrimaryAnalysis_*.rdb
```
