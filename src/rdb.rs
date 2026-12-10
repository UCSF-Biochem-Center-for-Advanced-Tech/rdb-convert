//! Reader for Roche SBX `.rdb` primary-analysis files (simplex reads).
//!
//! Format notes were worked out from the files themselves and checked against FASTQ written
//! by XOOS demux; see `docs/rdb-format.md`. No XOOS code was used.
//!
//! A file is a series of blocks. Each block has a 4 KiB header followed by a data region:
//!
//! ```text
//! 0x00  ".rdb" magic, u32 format version
//! 0x08  software version (NUL-padded string)
//! 0x28  run name (NUL-padded string)
//! 0x68  u32 cycle id (used in read names)
//! 0x6c  u8 device index (GPU, matches `capture/device_N`)
//! 0x6d  u8 alternates 0/1 from block to block (meaning unknown)
//! 0x70  u32 number of fields
//! 0x80  u64 data length (bytes, starting at 0x1000)
//! 0xa0  field table: per field, 64-byte name, u16 type, u64 bytes, u64 capacity
//! ```
//!
//! Data region, fields in table order, each starting on an 8-byte boundary (the region is
//! padded to a multiple of 8):
//! `molecular_traces_count` (u32 n), `molecular_traces_size` (u32 offsets[n+1]),
//! `molecular_traces` (2-bit bases), `molecular_traces_qscores` (2-bit qualities),
//! `molecular_traces_read_length` (u32[n]), `mt_cell_index` (u32[n]).
//! The next block starts at `0x1000 + data length`, rounded up to 4 KiB.

use anyhow::{Context, Result, bail, ensure};
use std::fs::File;
use std::io::{ErrorKind, Read, Seek, SeekFrom};
use std::path::Path;

const MAGIC: &[u8; 4] = b".rdb";
const HEADER_LEN: usize = 0x1000;
const FIELD_TABLE: usize = 0xa0;
const FIELD_LEN: usize = 82;
const BLOCK_ALIGN: u64 = 0x1000;

/// Base for each 2-bit code, most significant bits first.
const BASES: [u8; 4] = *b"ACGT";
/// Phred+33 quality for each 2-bit code (Q10, Q20, Q30, Q40).
const QUALS: [u8; 4] = *b"+5?I";
/// Alphabet for the 6-character read id derived from `mt_cell_index`.
const ID_ALPHABET: &[u8; 64] = b"0123456789ABCDEFGHIJKLMNOPQRSTUVWXYZabcdefghijklmnopqrstuvwxyz+_";

#[derive(Debug, Clone)]
pub struct BlockHeader {
    pub software_version: String,
    pub run_name: String,
    pub cycle_id: u32,
    pub device: u32,
    /// Byte 0x6d: 0 and 1 on alternate blocks. Meaning unknown.
    pub alternating: u8,
    pub data_len: u64,
    pub fields: Vec<Field>,
}

#[derive(Debug, Clone)]
pub struct Field {
    pub name: String,
    pub kind: u16,
    pub bytes: u64,
}

/// One decoded block: all reads it holds, as parallel arrays.
pub struct Block {
    pub header: BlockHeader,
    data: Vec<u8>,
    count: usize,
    offsets_at: usize,
    seq_at: usize,
    qual_at: usize,
    len_at: usize,
    cell_at: usize,
}

pub struct SbxRead<'a> {
    pub cell_index: u32,
    pub len: usize,
    packed_seq: &'a [u8],
    packed_qual: &'a [u8],
}

fn cstr(b: &[u8]) -> String {
    let end = b.iter().position(|&c| c == 0).unwrap_or(b.len());
    String::from_utf8_lossy(&b[..end]).into_owned()
}

fn u16_at(b: &[u8], o: usize) -> u16 {
    u16::from_le_bytes(b[o..o + 2].try_into().unwrap())
}
fn u32_at(b: &[u8], o: usize) -> u32 {
    u32::from_le_bytes(b[o..o + 4].try_into().unwrap())
}
fn u64_at(b: &[u8], o: usize) -> u64 {
    u64::from_le_bytes(b[o..o + 8].try_into().unwrap())
}
/// Sections inside a block start on 8-byte boundaries.
fn align8(x: usize) -> usize {
    (x + 7) & !7
}

impl BlockHeader {
    fn parse(h: &[u8]) -> Result<Self> {
        ensure!(&h[0..4] == MAGIC, "not an RDB block (bad magic)");
        let nfields = u32_at(h, 0x70) as usize;
        ensure!(
            FIELD_TABLE + nfields * FIELD_LEN <= HEADER_LEN,
            "field table too large ({nfields} fields)"
        );
        let fields = (0..nfields)
            .map(|i| {
                let o = FIELD_TABLE + i * FIELD_LEN;
                Field {
                    name: cstr(&h[o..o + 64]),
                    kind: u16_at(h, o + 64),
                    bytes: u64_at(h, o + 66),
                }
            })
            .collect();
        Ok(Self {
            software_version: cstr(&h[0x08..0x28]),
            run_name: cstr(&h[0x28..0x68]),
            cycle_id: u32_at(h, 0x68),
            device: u32::from(h[0x6c]),
            alternating: h[0x6d],
            data_len: u64_at(h, 0x80),
            fields,
        })
    }
}

impl Block {
    fn new(header: BlockHeader, data: Vec<u8>) -> Result<Self> {
        let names: Vec<&str> = header.fields.iter().map(|f| f.name.as_str()).collect();
        let expected = [
            "molecular_traces_count",
            "molecular_traces_size",
            "molecular_traces",
            "molecular_traces_qscores",
            "molecular_traces_read_length",
            "mt_cell_index",
        ];
        if names != expected {
            bail!("unsupported RDB field layout: {names:?}");
        }
        ensure!(data.len() >= 4, "block data too short");
        let count = u32_at(&data, 0) as usize;
        let offsets_at = 4;
        let seq_at = align8(offsets_at + 4 * (count + 1));
        ensure!(seq_at <= data.len(), "offset table overruns block");
        let seq_len = u32_at(&data, offsets_at + 4 * count) as usize;
        ensure!(
            seq_len as u64 == header.fields[2].bytes,
            "sequence length {seq_len} disagrees with field table {}",
            header.fields[2].bytes
        );
        let qual_at = align8(seq_at + seq_len);
        let len_at = align8(qual_at + seq_len);
        let cell_at = align8(len_at + 4 * count);
        // The data region is padded to a multiple of 8 bytes.
        let end = align8(cell_at + 4 * count);
        ensure!(
            end == data.len(),
            "block layout ends at {end} but data length is {}",
            data.len()
        );
        Ok(Self {
            header,
            data,
            count,
            offsets_at,
            seq_at,
            qual_at,
            len_at,
            cell_at,
        })
    }

    pub fn len(&self) -> usize {
        self.count
    }

    pub fn is_empty(&self) -> bool {
        self.count == 0
    }

    /// Give back the data buffer so it can be reused for another block.
    pub fn into_data(self) -> Vec<u8> {
        self.data
    }

    pub fn read(&self, i: usize) -> Result<SbxRead<'_>> {
        let start = u32_at(&self.data, self.offsets_at + 4 * i) as usize;
        let end = u32_at(&self.data, self.offsets_at + 4 * (i + 1)) as usize;
        let len = u32_at(&self.data, self.len_at + 4 * i) as usize;
        ensure!(
            end >= start && len.div_ceil(4) <= end - start,
            "read {i}: length {len} does not fit packed span {start}..{end}"
        );
        Ok(SbxRead {
            cell_index: u32_at(&self.data, self.cell_at + 4 * i),
            len,
            packed_seq: &self.data[self.seq_at + start..self.seq_at + end],
            packed_qual: &self.data[self.qual_at + start..self.qual_at + end],
        })
    }
}

/// Append `len` decoded symbols from `packed` (2 bits each, most significant first) to `out`.
fn unpack_append(packed: &[u8], len: usize, table: &[u8; 4], out: &mut Vec<u8>) {
    let start = out.len();
    out.reserve(len + 3);
    for &byte in &packed[..len.div_ceil(4)] {
        out.extend_from_slice(&[
            table[(byte >> 6) as usize],
            table[((byte >> 4) & 3) as usize],
            table[((byte >> 2) & 3) as usize],
            table[(byte & 3) as usize],
        ]);
    }
    out.truncate(start + len);
}

fn unpack(packed: &[u8], len: usize, table: &[u8; 4], out: &mut Vec<u8>) {
    out.clear();
    unpack_append(packed, len, table, out);
}

impl SbxRead<'_> {
    pub fn sequence(&self, out: &mut Vec<u8>) {
        unpack(self.packed_seq, self.len, &BASES, out);
    }
    pub fn qualities(&self, out: &mut Vec<u8>) {
        unpack(self.packed_qual, self.len, &QUALS, out);
    }
    /// Append the bases to `out` without clearing it.
    pub fn append_sequence(&self, out: &mut Vec<u8>) {
        unpack_append(self.packed_seq, self.len, &BASES, out);
    }
    /// Append the Phred+33 qualities to `out` without clearing it.
    pub fn append_qualities(&self, out: &mut Vec<u8>) {
        unpack_append(self.packed_qual, self.len, &QUALS, out);
    }
    /// 6-character id, as used in Roche read names.
    pub fn id(&self) -> [u8; 6] {
        let v = self.cell_index;
        std::array::from_fn(|k| ID_ALPHABET[((v >> (6 * (5 - k))) & 63) as usize])
    }
}

/// The read-name fields `{date}:{instrument}:{queue}:{run}` from a run name such as
/// `20261123_SEQ1022_Q1_R3_...`, or `None` if it does not have that form. Some runs store a
/// timestamp instead (`20261123_222413_10`); XOOS then writes `date:instrument:Q*:R*`.
pub fn run_name_fields(name: &str) -> Option<String> {
    let p: Vec<&str> = name.splitn(5, '_').collect();
    if p.len() < 4 {
        return None;
    }
    let digits = |s: &str| !s.is_empty() && s.bytes().all(|b| b.is_ascii_digit());
    let ok = p[0].len() == 8
        && digits(p[0])
        && !p[1].is_empty()
        && p[2].strip_prefix('Q').is_some_and(digits)
        && p[3].strip_prefix('R').is_some_and(digits);
    ok.then(|| p[..4].join(":"))
}

/// What XOOS writes when the run name has no date/instrument/queue/run fields.
pub const PLACEHOLDER_FIELDS: &str = "date:instrument:Q*:R*";

/// Read name prefix `{date}:{instrument}:{queue}:{run}:{cycle}`. The first four fields come
/// from the block's run name when it has that form, otherwise from `fallback`.
pub fn name_prefix(h: &BlockHeader, fallback: &str) -> String {
    let fields = run_name_fields(&h.run_name).unwrap_or_else(|| fallback.to_string());
    format!("{fields}:{}", h.cycle_id)
}

/// Where one block sits in its file, found from the block's header alone.
#[derive(Debug, Clone)]
pub struct BlockLocation {
    pub header: BlockHeader,
    /// File offset of the data region.
    pub data_offset: u64,
    pub data_len: usize,
    /// Number of reads in the block.
    pub count: u32,
    /// File offset of the next block.
    pub next: u64,
}

/// Read the block header at `pos` and the block's read count, without reading its data.
pub fn locate_block(file: &File, pos: u64) -> Result<BlockLocation> {
    use std::os::unix::fs::FileExt;
    let mut buf = [0u8; HEADER_LEN + 4];
    file.read_exact_at(&mut buf, pos)
        .with_context(|| format!("truncated RDB block header at byte {pos}"))?;
    let header = BlockHeader::parse(&buf[..HEADER_LEN])?;
    let data_len = usize::try_from(header.data_len)?;
    let count = if data_len >= 4 {
        u32_at(&buf, HEADER_LEN)
    } else {
        0
    };
    let next = (pos + HEADER_LEN as u64 + header.data_len).div_ceil(BLOCK_ALIGN) * BLOCK_ALIGN;
    Ok(BlockLocation {
        header,
        data_offset: pos + HEADER_LEN as u64,
        data_len,
        count,
        next,
    })
}

/// Read a located block's data into `buf` (a reused buffer; old contents are discarded).
pub fn read_block(file: &File, loc: &BlockLocation, mut buf: Vec<u8>) -> Result<Block> {
    use std::os::unix::fs::FileExt;
    buf.resize(loc.data_len, 0);
    file.read_exact_at(&mut buf, loc.data_offset)
        .context("truncated RDB block")?;
    Block::new(loc.header.clone(), buf)
}

/// Iterates over the blocks of one RDB file.
///
/// Blocks are read with one large read each straight into the caller's buffer, which can be
/// reused from block to block (no intermediate buffer, no zero-filling of a fresh allocation).
pub struct RdbReader {
    file: File,
    pos: u64,
    size: u64,
}

impl RdbReader {
    pub fn open(path: &Path) -> Result<Self> {
        let file = File::open(path).with_context(|| format!("opening {}", path.display()))?;
        let size = file.metadata()?.len();
        Ok(Self { file, pos: 0, size })
    }

    /// True once every block has been read.
    pub fn at_end(&self) -> bool {
        self.pos >= self.size
    }

    pub fn next_block(&mut self) -> Result<Option<Block>> {
        self.next_block_into(Vec::new())
    }

    /// Read the next block into `buf` (its old contents are discarded).
    pub fn next_block_into(&mut self, mut buf: Vec<u8>) -> Result<Option<Block>> {
        if self.at_end() {
            return Ok(None);
        }
        let mut hdr = [0u8; HEADER_LEN];
        match self.file.read_exact(&mut hdr) {
            Ok(()) => {}
            Err(e) if e.kind() == ErrorKind::UnexpectedEof => {
                bail!("truncated RDB block header at byte {}", self.pos)
            }
            Err(e) => return Err(e.into()),
        }
        let header = BlockHeader::parse(&hdr)?;
        let data_len = usize::try_from(header.data_len)?;
        // Only the part beyond the buffer's current length is zero-filled.
        buf.resize(data_len, 0);
        self.file
            .read_exact(&mut buf)
            .context("truncated RDB block")?;
        let total = (HEADER_LEN as u64 + header.data_len).div_ceil(BLOCK_ALIGN) * BLOCK_ALIGN;
        self.pos += total;
        self.file.seek(SeekFrom::Start(self.pos))?;
        Block::new(header, buf).map(Some)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn unpacks_msb_first() {
        let mut out = Vec::new();
        // 0b00_01_10_11 -> A C G T
        unpack(&[0b0001_1011, 0b1100_0000], 5, &BASES, &mut out);
        assert_eq!(out, b"ACGTT");
        unpack(&[0b0001_1011], 4, &QUALS, &mut out);
        assert_eq!(out, b"+5?I");
    }

    #[test]
    fn run_name_fields_need_the_usual_form() {
        assert_eq!(
            run_name_fields("20261123_SEQ1022_Q1_R3_ABLG_V3-DG_P5-conversion_82700956J").as_deref(),
            Some("20261123:SEQ1022:Q1:R3")
        );
        assert_eq!(run_name_fields("20261123_222413_10"), None);
        assert_eq!(run_name_fields("20261123_SEQ1022_Q1"), None);
        assert_eq!(run_name_fields("2026112_SEQ1022_Q1_R3"), None);
    }

    #[test]
    fn id_matches_roche_names() {
        let r = |v| {
            SbxRead {
                cell_index: v,
                len: 0,
                packed_seq: &[],
                packed_qual: &[],
            }
            .id()
        };
        assert_eq!(&r(12), b"00000C");
        assert_eq!(&r(23515788), b"01PjAC");
        assert_eq!(&r(4044), b"0000_C");
    }
}
