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
| 0x6c | u8 | device index (matches `capture/device_N`) |
| 0x6d | u8 | 0 and 1 on alternate blocks; meaning unknown (bytes 0x6e-0x6f are 0) |
| 0x70 | u32 | number of fields (6) |
| 0x80 | u64 | data length in bytes, from 0x1000 |
| 0x88 | 8 bytes | unknown (checksum or timestamp?) |
| 0x90 | u32 | 0xffff, unknown |
| 0xa0 | 82 bytes per field | 64-byte name, u16 type, u64 byte size, u64 capacity |

## Data region (fields in table order, each starting on an 8-byte boundary; the region is padded to a multiple of 8)
| Field | Content |
|---|---|
| `molecular_traces_count` | u32 n reads |
| `molecular_traces_size` | u32 offsets[n+1] into the packed arrays (the table's byte size says n entries; there are n+1) |
| `molecular_traces` | bases, 2 bits each, most significant first: A=0 C=1 G=2 T=3 |
| `molecular_traces_qscores` | qualities, same packing and offsets: 0=Q10 `+`, 1=Q20 `5`, 2=Q30 `?`, 3=Q40 `I` |
| `molecular_traces_read_length` | u32[n] read length in bases |
| `mt_cell_index` | u32[n] sensor cell the read came from; also the read id |

## Read names (as XOOS writes them)
`@{date}:{instrument}:{queue}:{run}:{cycle_id}:{id}`. The first four fields are the first four
`_`-separated parts of the run name, when it has that form. One run
(20261123_SEQ1022_Q1_R1_PhiX_Ladder_Lambda) stores a timestamp instead (`20261123_222413_10`);
XOOS then writes `date:instrument:Q*:R*`, and rdb-convert takes the fields from the run folder
name (recorded in `Reports/rdb_convert_info.tsv`). Reads XOOS assigns to a sample get
`:{flags}|{sample index}` appended. `id` is `mt_cell_index` as six 6-bit digits, most significant
first, using the alphabet `0-9A-Za-z+_`.

The 8-byte alignment only shows when the read count is odd or a trace section's length is not a
multiple of 8. An earlier 4-byte rule happened to fit device_3 file 1 and failed on device_0 and
device_1.

## Blocks and cycles
- Each block is one `cycle_id`, numbered from 0 across the run. Each RDB holds 20 consecutive
  cycles (file 1: cycles 0-19, file 100: 1980-1999), and the last file can hold fewer
  (device_3 file 276: 5500-5511).

## Devices and cells
- A device is one of the instrument's four GPUs (Roche AXELIOS output-structure docs), not a
  physical region or lane of the sensor.
- Each device owns a fixed, interleaved quarter of the sensor's cells: in every run of 16 cell
  indices, device d has indices 4d and 4d+1 (device_0: 0,1; device_1: 4,5; device_2: 8,9;
  device_3: 12,13). Indices 4d+2 and 4d+3 were never seen. No cell index appears in two devices.
- Cells are reused over time: device_0 file 1 and file 200 share 161,532 of 300,000 cell indices.
- The real physical lane is in the run's `*.summary.json`:
  `Sensor Module.Sensor Module Lane number used for the run queue` (1 in this run).

## Checked
- 10,000 of 10,000 reference reads identical (name, sequence, quality), device_3 file 000001.
- Block layout (8-byte sections, padded data region) holds for every block of run
  20261123_SEQ1022_Q1_R3: 1,104 RDB files, 22,048 blocks (11,167 with an odd read count), 0
  mismatches. Checked from headers and offset tables only.
- The shortest read seen in the RDB is 40 bp, so the instrument seems to drop shorter reads before
  writing the RDB.
- XOOS `raw_failed` is every read XOOS did not assign to a sample. It still holds 40-49 bp reads,
  so XOOS's `--min-read-length 50` does not apply to that output. `rdb2fastq` writes every read
  unless `--min-length` is given.
- XOOS writes one `raw_failed-NNNNNN.fastq.gz` per input RDB, numbered in input-list order
  (`file_provenance.tsv` maps each one back). Its gzip default is level 1.
