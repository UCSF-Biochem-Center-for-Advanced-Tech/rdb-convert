//! BGZF compression: gzip made of independent blocks of at most 64 KiB.
//!
//! Any gzip reader (gzip, zcat, Python, flate2's `MultiGzDecoder`) reads the result as one
//! stream, and htslib tools (`samtools fqidx`, `bgzip -t`) can index it. Because blocks are
//! independent, separate chunks of a file can be compressed on separate threads and
//! concatenated in order.

use anyhow::{Result, ensure};
use libdeflater::{CompressionLvl, Compressor, Crc};

/// Uncompressed bytes per block, as htslib uses.
const BLOCK_INPUT: usize = 0xff00;
/// Largest whole block BGZF allows (BSIZE is a u16 holding size - 1).
const MAX_BLOCK: usize = 0x10000;
const HEADER: usize = 18;
const FOOTER: usize = 8;

/// The empty block that marks the end of a BGZF file.
pub const EOF_BLOCK: [u8; 28] = [
    0x1f, 0x8b, 0x08, 0x04, 0, 0, 0, 0, 0, 0xff, 0x06, 0, b'B', b'C', 0x02, 0, 0x1b, 0, 0x03, 0, 0,
    0, 0, 0, 0, 0, 0, 0,
];

pub struct BgzfCompressor {
    deflate: Compressor,
    scratch: Vec<u8>,
}

impl BgzfCompressor {
    /// `level` is a libdeflate level, 1-12.
    pub fn new(level: u32) -> Result<Self> {
        let lvl = CompressionLvl::new(level as i32)
            .map_err(|_| anyhow::anyhow!("invalid compression level {level}"))?;
        Ok(Self {
            deflate: Compressor::new(lvl),
            scratch: Vec::new(),
        })
    }

    /// Compress `raw` as a series of BGZF blocks, appended to `out`. No EOF block is written.
    pub fn compress(&mut self, raw: &[u8], out: &mut Vec<u8>) -> Result<()> {
        for chunk in raw.chunks(BLOCK_INPUT) {
            self.block(chunk, out)?;
        }
        Ok(())
    }

    fn block(&mut self, input: &[u8], out: &mut Vec<u8>) -> Result<()> {
        let bound = self.deflate.deflate_compress_bound(input.len());
        self.scratch.resize(bound, 0);
        let n = self
            .deflate
            .deflate_compress(input, &mut self.scratch)
            .map_err(|e| anyhow::anyhow!("deflate failed: {e:?}"))?;
        if HEADER + n + FOOTER > MAX_BLOCK {
            // Did not compress enough to fit one block: split the input and try again.
            ensure!(input.len() > 1, "BGZF block cannot be made to fit");
            let (a, b) = input.split_at(input.len() / 2);
            self.block(a, out)?;
            return self.block(b, out);
        }
        let bsize = (HEADER + n + FOOTER - 1) as u16;
        out.extend_from_slice(&[
            0x1f, 0x8b, 0x08, 0x04, 0, 0, 0, 0, 0, 0xff, 0x06, 0, b'B', b'C', 0x02, 0,
        ]);
        out.extend_from_slice(&bsize.to_le_bytes());
        out.extend_from_slice(&self.scratch[..n]);
        let mut crc = Crc::new();
        crc.update(input);
        out.extend_from_slice(&crc.sum().to_le_bytes());
        out.extend_from_slice(&(input.len() as u32).to_le_bytes());
        Ok(())
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use flate2::read::MultiGzDecoder;
    use std::io::Read;

    #[test]
    fn round_trips_through_gzip() {
        let raw: Vec<u8> = (0..300_000u32)
            .flat_map(|i| (i % 251).to_le_bytes())
            .collect();
        let mut c = BgzfCompressor::new(1).unwrap();
        let mut out = Vec::new();
        c.compress(&raw[..500_000], &mut out).unwrap();
        c.compress(&raw[500_000..], &mut out).unwrap();
        out.extend_from_slice(&EOF_BLOCK);
        let mut back = Vec::new();
        MultiGzDecoder::new(&out[..])
            .read_to_end(&mut back)
            .unwrap();
        assert_eq!(back, raw);
    }
}
