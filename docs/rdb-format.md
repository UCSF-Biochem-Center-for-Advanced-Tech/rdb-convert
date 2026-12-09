# RDB format notes (SBX simplex primary analysis, software 18.2.15)

Worked out from run `20261123_SEQ1022_Q1_R3_ABLG_V3-DG_P5-conversion_82700956J` and checked
read-for-read against the FASTQ that XOOS demux 1.2.0 wrote to `raw_failed/`. No XOOS code used.

## File
A sequence of blocks (about 220-330 MB each; the last one can be small). Each block is a 4 KiB
header plus a data region; the next block starts at `0x1000 + data_len`, rounded up to 4 KiB.

## Block header (little-endian)
| Offset | Type | Meaning |
|---|---|---|
| 0x00 | 4 bytes | magic `.rdb` |
| 0x04 | u32 | format version (0x00010000) |
| 0x08 | string | software version, e.g. `18.2.15` |
| 0x28 | string | run name |
| 0x68 | u32 | cycle id (5th field of read names) |
| 0x6c | u32 | device index (matches `capture/device_N`) |
| 0x70 | u32 | number of fields (6) |
| 0x80 | u64 | data length in bytes, from 0x1000 |
| 0x88 | 8 bytes | unknown (checksum or timestamp?) |
| 0x90 | u32 | 0xffff, unknown |
| 0xa0 | 82 bytes per field | 64-byte name, u16 type, u64 byte size, u64 capacity |

## Data region (fields in table order, each starting on a 4-byte boundary)
| Field | Content |
|---|---|
| `molecular_traces_count` | u32 n reads |
| `molecular_traces_size` | u32 offsets[n+1] into the packed arrays (the table's byte size says n entries; there are n+1) |
| `molecular_traces` | bases, 2 bits each, most significant first: A=0 C=1 G=2 T=3 |
| `molecular_traces_qscores` | qualities, same packing and offsets: 0=Q10 `+`, 1=Q20 `5`, 2=Q30 `?`, 3=Q40 `I` |
| `molecular_traces_read_length` | u32[n] read length in bases |
| `mt_cell_index` | u32[n] read id |

## Read names (as XOOS writes them)
`@{date}:{instrument}:{queue}:{run}:{cycle_id}:{id}`. The first four fields are the first four
`_`-separated parts of the run name. `id` is `mt_cell_index` as six 6-bit digits, most significant
first, using the alphabet `0-9A-Za-z+_`.

## Checked
- 10,000 of 10,000 reference reads identical (name, sequence, quality), device_3 file 000001.
- The shortest read seen in the RDB is 40 bp, so the instrument seems to drop shorter reads before
  writing the RDB.
- XOOS `raw_failed` is every read XOOS did not assign to a sample. It still holds 40-49 bp reads,
  so XOOS's `--min-read-length 50` does not apply to that output. `rdb2fastq` writes every read
  unless `--min-length` is given.
- XOOS writes one `raw_failed-NNNNNN.fastq.gz` per input RDB, numbered in input-list order
  (`file_provenance.tsv` maps each one back). Its gzip default is level 1.
