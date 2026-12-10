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
use std::io::{BufReader, ErrorKind, Read};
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

/// Read name prefix `{date}:{instrument}:{queue}:{run}:{cycle}` from the run name
/// (`20261123_SEQ1022_Q1_R3_...`).
pub fn name_prefix(h: &BlockHeader) -> String {
    let parts: Vec<&str> = h.run_name.splitn(5, '_').collect();
    let first4 = parts.iter().take(4).copied().collect::<Vec<_>>().join(":");
    format!("{first4}:{}", h.cycle_id)
}

/// Iterates over the blocks of one RDB file.
pub struct RdbReader {
    inner: BufReader<File>,
}

impl RdbReader {
    pub fn open(path: &Path) -> Result<Self> {
        let f = File::open(path).with_context(|| format!("opening {}", path.display()))?;
        Ok(Self {
            inner: BufReader::with_capacity(1 << 20, f),
        })
    }

    pub fn next_block(&mut self) -> Result<Option<Block>> {
        let mut hdr = vec![0u8; HEADER_LEN];
        match self.inner.read_exact(&mut hdr) {
            Ok(()) => {}
            Err(e) if e.kind() == ErrorKind::UnexpectedEof => return Ok(None),
            Err(e) => return Err(e.into()),
        }
        let header = BlockHeader::parse(&hdr)?;
        let data_len = usize::try_from(header.data_len)?;
        let mut data = vec![0u8; data_len];
        self.inner
            .read_exact(&mut data)
            .context("truncated RDB block")?;
        let total = (HEADER_LEN as u64 + header.data_len).div_ceil(BLOCK_ALIGN) * BLOCK_ALIGN;
        let pad = total - HEADER_LEN as u64 - header.data_len;
        std::io::copy(&mut (&mut self.inner).take(pad), &mut std::io::sink())?;
        Block::new(header, data).map(Some)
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
