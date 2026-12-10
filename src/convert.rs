//! RDB -> FASTQ conversion with parallel compression and deterministic output.
//!
//! One reader thread reads blocks in input order and stays one block ahead. Each block is cut
//! into chunks of reads; chunks are formatted and compressed in parallel (rayon), then written
//! to their output file in order. Output is therefore the same on every run, whatever the
//! thread count.

use anyhow::{Context, Result, bail, ensure};
use rayon::prelude::*;
use std::fs::File;
use std::io::{BufWriter, Write};
use std::path::{Path, PathBuf};
use std::sync::mpsc::sync_channel;

use crate::bgzf::{BgzfCompressor, EOF_BLOCK};
use crate::rdb::{Block, BlockHeader, RdbReader, name_prefix};
use crate::run::{Naming, RdbInput};

/// Reads per parallel work item.
const CHUNK_READS: usize = 8192;

#[derive(Debug, Clone)]
pub struct Options {
    /// Drop reads shorter than this (0 keeps all).
    pub min_length: usize,
    /// Read at most this many reads from each RDB (testing).
    pub max_reads: Option<u64>,
    /// Compression level 1-9; 0 writes plain FASTQ.
    pub level: u32,
    pub layout: Layout,
    pub naming: Naming,
    pub lane: u32,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Layout {
    /// One file per lane, devices merged.
    Merged,
    /// One file per lane and device.
    ByDevice,
    /// One file per input RDB (debugging, comparison with XOOS `raw_failed`).
    PerRdb,
}

/// One output FASTQ.
pub struct Target {
    pub file_name: String,
    pub sample: String,
    pub lane: u32,
    pub device: Option<u32>,
    pub reads: u64,
    pub bases: u64,
    out: BufWriter<File>,
}

#[derive(Debug, Clone, Default)]
pub struct InputStats {
    pub blocks: u64,
    pub reads: u64,
    pub written: u64,
    pub too_short: u64,
}

pub struct Outcome {
    pub targets: Vec<Target>,
    /// Same order as the inputs.
    pub inputs: Vec<InputStats>,
    /// Index into `targets` for each input.
    pub target_of: Vec<usize>,
    /// Header of the first block read.
    pub first_header: Option<BlockHeader>,
}

fn per_rdb_name(input: &RdbInput, gzip: bool) -> String {
    let stem = input
        .path
        .file_stem()
        .unwrap_or_default()
        .to_string_lossy()
        .into_owned();
    let ext = if gzip { "fastq.gz" } else { "fastq" };
    format!("device_{}_{stem}.{ext}", input.device)
}

fn make_targets(
    inputs: &[RdbInput],
    out_dir: &Path,
    opts: &Options,
) -> Result<(Vec<Target>, Vec<usize>)> {
    let mut targets: Vec<Target> = Vec::new();
    let mut target_of = Vec::with_capacity(inputs.len());
    for input in inputs {
        let (file_name, device) = match opts.layout {
            Layout::Merged => (opts.naming.fastq("Undetermined", 0, opts.lane, None), None),
            Layout::ByDevice => (
                opts.naming
                    .fastq("Undetermined", 0, opts.lane, Some(input.device)),
                Some(input.device),
            ),
            Layout::PerRdb => (per_rdb_name(input, opts.level > 0), Some(input.device)),
        };
        let idx = match targets.iter().position(|t| t.file_name == file_name) {
            Some(i) => i,
            None => {
                let path = out_dir.join(&file_name);
                let f =
                    File::create(&path).with_context(|| format!("creating {}", path.display()))?;
                targets.push(Target {
                    file_name,
                    sample: "Undetermined".into(),
                    lane: opts.lane,
                    device,
                    reads: 0,
                    bases: 0,
                    out: BufWriter::with_capacity(4 << 20, f),
                });
                targets.len() - 1
            }
        };
        target_of.push(idx);
    }
    Ok((targets, target_of))
}

/// One compressed (or plain) chunk of FASTQ and its counts.
struct ChunkOut {
    bytes: Vec<u8>,
    written: u64,
    too_short: u64,
    bases: u64,
}

fn format_chunk(
    block: &Block,
    prefix: &str,
    range: std::ops::Range<usize>,
    min_length: usize,
    raw: &mut Vec<u8>,
) -> Result<(u64, u64, u64)> {
    raw.clear();
    let (mut written, mut short, mut bases) = (0u64, 0u64, 0u64);
    for i in range {
        let r = block.read(i)?;
        if r.len < min_length {
            short += 1;
            continue;
        }
        raw.push(b'@');
        raw.extend_from_slice(prefix.as_bytes());
        raw.push(b':');
        raw.extend_from_slice(&r.id());
        raw.push(b'\n');
        r.append_sequence(raw);
        raw.extend_from_slice(b"\n+\n");
        r.append_qualities(raw);
        raw.push(b'\n');
        written += 1;
        bases += r.len as u64;
    }
    Ok((written, short, bases))
}

pub fn convert(inputs: &[RdbInput], out_dir: &Path, opts: &Options) -> Result<Outcome> {
    let (mut targets, target_of) = make_targets(inputs, out_dir, opts)?;
    let mut stats = vec![InputStats::default(); inputs.len()];
    let mut first_header = None;
    let max_reads = opts.max_reads;

    let (tx, rx) = sync_channel::<(usize, Block, usize)>(1);
    std::thread::scope(|scope| -> Result<()> {
        let reader = scope.spawn(move || -> Result<()> {
            for (idx, input) in inputs.iter().enumerate() {
                let mut reader = RdbReader::open(&input.path)?;
                let mut left = max_reads.unwrap_or(u64::MAX);
                while left > 0 {
                    let Some(block) = reader
                        .next_block()
                        .with_context(|| format!("reading {}", input.path.display()))?
                    else {
                        break;
                    };
                    ensure!(
                        block.header.device == input.device,
                        "{}: block header says device {} but the folder says device_{}",
                        input.path.display(),
                        block.header.device,
                        input.device
                    );
                    let take = (block.len() as u64).min(left) as usize;
                    left -= take as u64;
                    if tx.send((idx, block, take)).is_err() {
                        return Ok(()); // consumer stopped on an error
                    }
                }
            }
            Ok(())
        });

        let result = (|| -> Result<()> {
            for (idx, block, take) in rx.iter() {
                if first_header.is_none() {
                    first_header = Some(block.header.clone());
                }
                let prefix = name_prefix(&block.header);
                let ranges: Vec<_> = (0..take)
                    .step_by(CHUNK_READS)
                    .map(|s| s..(s + CHUNK_READS).min(take))
                    .collect();
                let level = opts.level;
                let min_length = opts.min_length;
                let chunks: Vec<ChunkOut> = ranges
                    .into_par_iter()
                    .map_init(
                        || {
                            (
                                (level > 0).then(|| BgzfCompressor::new(level)),
                                Vec::<u8>::new(),
                            )
                        },
                        |(comp, raw), range| -> Result<ChunkOut> {
                            let (written, too_short, bases) =
                                format_chunk(&block, &prefix, range, min_length, raw)?;
                            let bytes = match comp {
                                Some(c) => {
                                    let c = c.as_mut().map_err(|e| anyhow::anyhow!("{e}"))?;
                                    let mut out = Vec::with_capacity(raw.len() / 3);
                                    c.compress(raw, &mut out)?;
                                    out
                                }
                                None => raw.clone(),
                            };
                            Ok(ChunkOut {
                                bytes,
                                written,
                                too_short,
                                bases,
                            })
                        },
                    )
                    .collect::<Result<_>>()?;
                let t = &mut targets[target_of[idx]];
                let s = &mut stats[idx];
                s.blocks += 1;
                s.reads += take as u64;
                for c in chunks {
                    t.out.write_all(&c.bytes)?;
                    t.reads += c.written;
                    t.bases += c.bases;
                    s.written += c.written;
                    s.too_short += c.too_short;
                }
            }
            Ok(())
        })();
        drop(rx);
        let read_result = reader.join().expect("reader thread panicked");
        result?;
        read_result
    })?;

    for t in &mut targets {
        if opts.level > 0 {
            t.out.write_all(&EOF_BLOCK)?;
        }
        t.out.flush()?;
    }
    Ok(Outcome {
        targets,
        inputs: stats,
        target_of,
        first_header,
    })
}

/// Refuse to write into a folder that already has files in it, unless `force`.
pub fn prepare_output(out_dir: &Path, force: bool) -> Result<()> {
    if out_dir.exists() {
        let non_empty = std::fs::read_dir(out_dir)?.next().is_some();
        if non_empty && !force {
            bail!(
                "output folder {} is not empty (use --force to write into it anyway)",
                out_dir.display()
            );
        }
    }
    std::fs::create_dir_all(out_dir.join("Reports"))?;
    Ok(())
}

/// Key facts about the conversion, for `Reports/`.
pub struct RunInfo {
    pub command: String,
    pub lane_source: String,
    pub sensor_module: Option<String>,
    pub summary_json: Option<PathBuf>,
}

/// Write `Reports/`: bcl-convert-style `Demultiplex_Stats.csv` and `fastq_list.csv`, plus
/// `rdb_inputs.tsv` (per-RDB provenance) and `rdb_convert_info.tsv`.
pub fn write_reports(
    out_dir: &Path,
    inputs: &[RdbInput],
    outcome: &Outcome,
    opts: &Options,
    info: &RunInfo,
) -> Result<()> {
    let rep = out_dir.join("Reports");

    // Demultiplex_Stats.csv: one row per lane and sample (devices summed), as bcl-convert.
    let mut rows: Vec<(u32, String, u64)> = Vec::new();
    for t in &outcome.targets {
        match rows.iter_mut().find(|r| r.0 == t.lane && r.1 == t.sample) {
            Some(r) => r.2 += t.reads,
            None => rows.push((t.lane, t.sample.clone(), t.reads)),
        }
    }
    let mut f = BufWriter::new(File::create(rep.join("Demultiplex_Stats.csv"))?);
    writeln!(
        f,
        "Lane,SampleID,Index,# Reads,# Perfect Index Reads,# One Mismatch Index Reads,\
         # Two Mismatch Index Reads,% Reads,% Perfect Index Reads,% One Mismatch Index Reads,\
         % Two Mismatch Index Reads"
    )?;
    for (lane, sample, reads) in &rows {
        let lane_total: u64 = rows.iter().filter(|r| r.0 == *lane).map(|r| r.2).sum();
        let frac = if lane_total > 0 {
            *reads as f64 / lane_total as f64
        } else {
            0.0
        };
        writeln!(
            f,
            "{lane},{sample},,{reads},0,0,0,{frac:.4},0.0000,0.0000,0.0000"
        )?;
    }
    f.flush()?;

    // fastq_list.csv, bcl-convert columns; Read2File is empty (single read).
    let mut f = BufWriter::new(File::create(rep.join("fastq_list.csv"))?);
    writeln!(f, "RGID,RGSM,RGLB,Lane,Read1File,Read2File")?;
    for t in &outcome.targets {
        let rgid = match t.device {
            Some(d) => format!("{}.L{}.D{}", t.sample, t.lane, d + 1),
            None => format!("{}.L{}", t.sample, t.lane),
        };
        writeln!(
            f,
            "{rgid},{},UnknownLibrary,{},{},",
            t.sample, t.lane, t.file_name
        )?;
    }
    f.flush()?;

    // Per-RDB provenance.
    let mut f = BufWriter::new(File::create(rep.join("rdb_inputs.tsv"))?);
    writeln!(
        f,
        "device\tchunk\trdb\toutput_file\tblocks\treads\twritten\ttoo_short"
    )?;
    for (i, input) in inputs.iter().enumerate() {
        let s = &outcome.inputs[i];
        writeln!(
            f,
            "{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}",
            input.device,
            input.chunk,
            input.path.display(),
            outcome.targets[outcome.target_of[i]].file_name,
            s.blocks,
            s.reads,
            s.written,
            s.too_short
        )?;
    }
    f.flush()?;

    // Run-level facts.
    let h = outcome.first_header.as_ref();
    let mut devices: Vec<u32> = inputs.iter().map(|i| i.device).collect();
    devices.sort_unstable();
    devices.dedup();
    let total = |g: fn(&InputStats) -> u64| outcome.inputs.iter().map(g).sum::<u64>();
    let mut f = BufWriter::new(File::create(rep.join("rdb_convert_info.tsv"))?);
    let kv: Vec<(&str, String)> = vec![
        ("rdb_convert_version", env!("CARGO_PKG_VERSION").into()),
        ("command", info.command.clone()),
        ("run_name", h.map_or(String::new(), |h| h.run_name.clone())),
        (
            "rdb_software_version",
            h.map_or(String::new(), |h| h.software_version.clone()),
        ),
        ("lane", opts.lane.to_string()),
        ("lane_source", info.lane_source.clone()),
        (
            "sensor_module",
            info.sensor_module.clone().unwrap_or_default(),
        ),
        (
            "summary_json",
            info.summary_json
                .as_ref()
                .map_or(String::new(), |p| p.display().to_string()),
        ),
        ("rdb_files", inputs.len().to_string()),
        (
            "devices",
            devices
                .iter()
                .map(|d| d.to_string())
                .collect::<Vec<_>>()
                .join(","),
        ),
        ("min_length", opts.min_length.to_string()),
        (
            "max_reads_per_rdb",
            opts.max_reads.map_or("all".into(), |m| m.to_string()),
        ),
        ("reads", total(|s| s.reads).to_string()),
        ("reads_written", total(|s| s.written).to_string()),
        ("reads_too_short", total(|s| s.too_short).to_string()),
    ];
    for (k, v) in kv {
        writeln!(f, "{k}\t{v}")?;
    }
    f.flush()?;
    Ok(())
}
