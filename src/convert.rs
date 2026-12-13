//! RDB -> FASTQ conversion: indexers, readers, a pool of workers, in-order writers.
//!
//! ```text
//!  32 indexers  -> sequencer -> R readers          -> W workers          -> orderer   -> writers
//!  read block      queues the   take a pooled         format + BGZF-       releases     one per
//!  headers only,   blocks in    buffer, then the      compress one chunk   chunks in    group of
//!  whole files     run order    next block; read it,  (own compressor)     run order    output
//!  in parallel                  cut into chunks                                         files
//!                                      ^                                                  |
//!                                      +--- buffer returns once its last chunk is written-+
//! ```
//!
//! Indexers read only each block's 4 KiB header and read count. A header read can take ~16 ms
//! on network or ZFS storage, and each gives the next block's position, so whole files are
//! indexed in parallel and a sequencer puts their blocks back in run order. Readers take
//! blocks from that queue, so they all work on the next blocks the writers need, and reading
//! runs in parallel even within one file. Every chunk is numbered (input, block, chunk); the
//! orderer releases chunks strictly in that order, so output is byte-identical whatever the
//! thread counts.
//!
//! Memory is bounded by a fixed pool of block buffers; a buffer returns only once all of its
//! chunks are written. A reader takes a buffer *before* taking the next block, so the earliest
//! unfinished block always has a buffer and the pipeline cannot deadlock.

use anyhow::{Context, Result, anyhow, bail, ensure};
use crossbeam_channel::{Receiver, RecvTimeoutError, Sender, bounded, unbounded};
use std::collections::BTreeMap;
use std::fs::File;
use std::io::{BufWriter, Write};
use std::ops::Range;
use std::path::{Path, PathBuf};
use std::sync::Arc;
use std::sync::atomic::{AtomicBool, AtomicUsize, Ordering};
use std::time::Duration;

use crate::bgzf::{BgzfCompressor, EOF_BLOCK};
use crate::config::{PartialReads, ReverseReads};
use crate::demux::{DemuxStats, Demuxer};
use crate::rdb::{Block, BlockHeader, BlockLocation, locate_block, name_prefix, read_block};
use crate::run::{Naming, RdbInput};

/// Reads per work item. Changing it changes where BGZF blocks fall (not the content).
const CHUNK_READS: usize = 8192;
/// Block buffers in the pool per reader (a block is up to about 300 MB).
const BUFFERS_PER_READER: usize = 2;
/// Blocks queued ahead of the readers.
const INDEX_AHEAD: usize = 64;
/// Threads indexing block headers.
const INDEXERS: usize = 32;
/// How many files indexing may run ahead of the readers.
const INDEX_FILES_AHEAD: usize = 256;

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
    pub threads: Threads,
    /// Read-name fields `{date}:{instrument}:{queue}:{run}` to use when a block's run name
    /// does not have that form (see [`crate::rdb::run_name_fields`]).
    pub name_fallback: String,
}

/// Thread counts for each stage.
#[derive(Debug, Clone, Copy)]
pub struct Threads {
    pub readers: usize,
    pub workers: usize,
    pub writers: usize,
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
    /// Path relative to the output folder.
    pub file_name: String,
    pub sample: String,
    pub project: Option<String>,
    /// Holds a sample's partial reads (`partial_reads = "separate"`).
    pub partial: bool,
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
    /// Demultiplexing counts (demux mode only).
    pub demux: Option<DemuxStats>,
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
                    project: None,
                    partial: false,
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

/// Output files and lookup tables for demultiplexing. Files are numbered
/// `bin * n_groups + group`: a bin is Undetermined, a sample, or a sample's partial reads; a
/// group is all devices (merged) or one device.
struct DemuxPlan<'a> {
    dm: &'a Demuxer,
    n_groups: usize,
    /// Device group of each input.
    group_of: Vec<usize>,
    bin_main: Vec<usize>,
    bin_partial: Vec<Option<usize>>,
    n_bins: usize,
    min_trimmed: usize,
}

fn make_demux_targets<'a>(
    dm: &'a Demuxer,
    inputs: &[RdbInput],
    out_dir: &Path,
    opts: &Options,
) -> Result<(Vec<Target>, DemuxPlan<'a>)> {
    ensure!(
        opts.layout != Layout::PerRdb,
        "--per-rdb cannot be combined with a sample configuration"
    );
    let d = &dm.design;
    let mut devices: Vec<u32> = inputs.iter().map(|i| i.device).collect();
    devices.sort_unstable();
    devices.dedup();
    let by_device = opts.layout == Layout::ByDevice;
    let group_devices: Vec<Option<u32>> = if by_device {
        devices.iter().map(|&d| Some(d)).collect()
    } else {
        vec![None]
    };
    let group_of = inputs
        .iter()
        .map(|i| {
            if by_device {
                devices.iter().position(|&d| d == i.device).unwrap()
            } else {
                0
            }
        })
        .collect();
    let bins = dm.bins();
    let mut bin_main = vec![0; d.samples.len()];
    let mut bin_partial = vec![None; d.samples.len()];
    let mut targets = Vec::new();
    for (b, bin) in bins.iter().enumerate() {
        for dev in &group_devices {
            let (file_name, sample, project) = match bin.sample {
                None => (
                    opts.naming.fastq("Undetermined", 0, opts.lane, *dev),
                    "Undetermined".to_string(),
                    None,
                ),
                Some(si) => {
                    let s = &d.samples[si];
                    let proj = &d.projects[s.project].name;
                    let base = opts.naming.fastq(&s.id, s.s_num, opts.lane, *dev);
                    let rel = if bin.partial {
                        format!("{proj}/partial/{base}")
                    } else {
                        format!("{proj}/{base}")
                    };
                    (rel, s.id.clone(), Some(proj.clone()))
                }
            };
            let path = out_dir.join(&file_name);
            if let Some(parent) = path.parent() {
                std::fs::create_dir_all(parent)?;
            }
            let f = File::create(&path).with_context(|| format!("creating {}", path.display()))?;
            targets.push(Target {
                file_name,
                sample,
                project,
                partial: bin.partial,
                lane: opts.lane,
                device: *dev,
                reads: 0,
                bases: 0,
                out: BufWriter::with_capacity(1 << 20, f),
            });
        }
        if let Some(si) = bin.sample {
            if bin.partial {
                bin_partial[si] = Some(b);
            } else {
                bin_main[si] = b;
            }
        }
    }
    let plan = DemuxPlan {
        dm,
        n_groups: group_devices.len(),
        group_of,
        bin_main,
        bin_partial,
        n_bins: bins.len(),
        min_trimmed: d.min_trimmed_length,
    };
    Ok((targets, plan))
}

/// Compressed (or plain) FASTQ for one output file, from one chunk.
struct Piece {
    target: usize,
    bytes: Vec<u8>,
    written: u64,
    bases: u64,
}

/// What a worker made of one chunk.
#[derive(Default)]
struct ChunkOut {
    pieces: Vec<Piece>,
    written: u64,
    too_short: u64,
    stats: Option<Box<DemuxStats>>,
}

/// `suffix` goes on the read id itself (before the space), so aligners keep it in the
/// read name: `:full` / `:partial` / `:open` for demultiplexed reads.
fn push_record(
    raw: &mut Vec<u8>,
    prefix: &str,
    id: &[u8],
    suffix: &[u8],
    comment: &[u8],
    seq: &[u8],
    qual: &[u8],
) {
    raw.push(b'@');
    if !prefix.is_empty() {
        raw.extend_from_slice(prefix.as_bytes());
        raw.push(b':');
    }
    raw.extend_from_slice(id);
    raw.extend_from_slice(suffix);
    if !comment.is_empty() {
        raw.push(b' ');
        raw.extend_from_slice(comment);
    }
    raw.push(b'\n');
    raw.extend_from_slice(seq);
    raw.extend_from_slice(b"\n+\n");
    raw.extend_from_slice(qual);
    raw.push(b'\n');
}

/// Per-worker scratch space for demultiplexing.
struct DemuxScratch {
    raws: Vec<Vec<u8>>,
    counts: Vec<(u64, u64)>,
    seq: Vec<u8>,
    qual: Vec<u8>,
    comment: Vec<u8>,
    /// Reverse-complemented output of reversed reads.
    rseq: Vec<u8>,
    rqual: Vec<u8>,
}

/// Append the reverse complement of `s` to `out`.
fn push_revcomp(out: &mut Vec<u8>, s: &[u8]) {
    out.extend(s.iter().rev().map(|b| match b {
        b'A' => b'T',
        b'C' => b'G',
        b'G' => b'C',
        b'T' => b'A',
        other => *other,
    }));
}

/// Classify and format one chunk into per-bin FASTQ text; returns (written, too_short).
fn demux_chunk(
    plan: &DemuxPlan,
    block: &Block,
    prefix: &str,
    range: Range<usize>,
    min_length: usize,
    sc: &mut DemuxScratch,
    stats: &mut DemuxStats,
) -> Result<(u64, u64)> {
    let (mut written, mut short) = (0u64, 0u64);
    for r in sc.raws.iter_mut() {
        r.clear();
    }
    sc.counts.iter_mut().for_each(|c| *c = (0, 0));
    for i in range {
        let r = block.read(i)?;
        sc.seq.clear();
        sc.qual.clear();
        r.append_sequence(&mut sc.seq);
        r.append_qualities(&mut sc.qual);
        let (w, sh) = demux_read(plan, prefix, &r.id(), min_length, sc, stats);
        written += w;
        short += sh;
    }
    Ok((written, short))
}

/// Classify one read already in `sc.seq` / `sc.qual` and append it to its bin.
/// Returns (written, too_short) as 0/1.
fn demux_read(
    plan: &DemuxPlan,
    prefix: &str,
    id: &[u8],
    min_length: usize,
    sc: &mut DemuxScratch,
    stats: &mut DemuxStats,
) -> (u64, u64) {
    let d = &plan.dm.design;
    let call = plan.dm.classify(&sc.seq);
    stats.count(d, &call, sc.seq.len());
    let Some(si) = call.sample else {
        if sc.seq.len() < min_length {
            stats.undetermined_too_short += 1;
            return (0, 1);
        }
        // Why it is here (`:no_index_match`, ...), and the index windows read, bcl-convert
        // style (`1:N:0:{i7}+{i5}`, N where a slot was not read), when a structure was found.
        sc.rseq.clear();
        sc.rseq.push(b':');
        sc.rseq.extend_from_slice(call.reason.name().as_bytes());
        sc.comment.clear();
        if let Some(st) = call.structure {
            sc.comment.extend_from_slice(b"1:N:0:");
            for (n, k) in [1usize, 0].into_iter().enumerate() {
                if n == 1 {
                    sc.comment.push(b'+');
                }
                match call.idx[k].clone() {
                    Some(r) => sc.comment.extend_from_slice(
                        &sc.seq[r.start.min(sc.seq.len())..r.end.min(sc.seq.len())],
                    ),
                    None => sc.comment.push(b'N'),
                }
            }
            sc.comment.extend_from_slice(b" st:");
            sc.comment
                .extend_from_slice(d.structures[st].name.as_bytes());
            if call.reverse {
                sc.comment.extend_from_slice(b":rev");
            }
        }
        push_record(
            &mut sc.raws[0],
            prefix,
            id,
            &sc.rseq,
            &sc.comment,
            &sc.seq,
            &sc.qual,
        );
        sc.counts[0].0 += 1;
        sc.counts[0].1 += sc.seq.len() as u64;
        stats.undetermined_written += 1;
        return (1, 0);
    };
    let s = &d.samples[si];
    let ss = &mut stats.samples[si];
    let keep = if s.trim {
        call.insert.clone()
    } else {
        0..sc.seq.len()
    };
    if keep.len() < plan.min_trimmed {
        ss.too_short += 1;
        return (0, 1);
    }
    // Open reads (nothing after the insert in the template) cannot be judged partial.
    let bin = if call.full || call.open {
        plan.bin_main[si]
    } else {
        match s.partial_reads {
            PartialReads::Include => plan.bin_main[si],
            PartialReads::Separate => plan.bin_partial[si].expect("partial bin"),
            PartialReads::Exclude => {
                ss.partial_not_written += 1;
                return (0, 0);
            }
        }
    };
    // Reads from the other end are turned to the template's strand (unless as_read).
    let flip = call.reverse && d.structures[s.structure].reverse_reads == ReverseReads::Revcomp;
    // bcl-convert style comment: 1:N:0:{i7}+{i5} (observed), one index alone if only one.
    sc.comment.clear();
    sc.comment.extend_from_slice(b"1:N:0:");
    let obs = |out: &mut Vec<u8>, k: usize| match call.idx[k].clone() {
        Some(r) if flip => push_revcomp(out, &sc.seq[r]),
        Some(r) => out.extend_from_slice(&sc.seq[r]),
        None => out.push(b'N'),
    };
    match (s.index[1].is_some(), s.index[0].is_some()) {
        (true, true) => {
            obs(&mut sc.comment, 1);
            sc.comment.push(b'+');
            obs(&mut sc.comment, 0);
        }
        (true, false) => obs(&mut sc.comment, 1),
        _ => obs(&mut sc.comment, 0),
    }
    let (seq, qual) = if flip {
        sc.rseq.clear();
        sc.rqual.clear();
        push_revcomp(&mut sc.rseq, &sc.seq[keep.clone()]);
        sc.rqual.extend(sc.qual[keep.clone()].iter().rev());
        (&sc.rseq[..], &sc.rqual[..])
    } else {
        (&sc.seq[keep.clone()], &sc.qual[keep.clone()])
    };
    let class: &[u8] = match call.class() {
        1 => b":full",
        2 => b":open",
        _ => b":partial",
    };
    push_record(&mut sc.raws[bin], prefix, id, class, &sc.comment, seq, qual);
    sc.counts[bin].0 += 1;
    sc.counts[bin].1 += keep.len() as u64;
    ss.written += 1;
    ss.written_bases += keep.len() as u64;
    (1, 0)
}

fn format_chunk(
    block: &Block,
    prefix: &str,
    range: Range<usize>,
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

/// A block whose buffer goes back to the pool when the last chunk using it is written.
struct PooledBlock {
    block: Option<Block>,
    prefix: String,
    home: Sender<Vec<u8>>,
}

impl PooledBlock {
    fn block(&self) -> &Block {
        self.block.as_ref().expect("block present until drop")
    }
}

impl Drop for PooledBlock {
    fn drop(&mut self) {
        if let Some(b) = self.block.take() {
            let _ = self.home.send(b.into_data());
        }
    }
}

/// Position of a chunk in run order.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord)]
struct Key {
    input: u32,
    block: u32,
    chunk: u32,
}

/// Where a chunk sits, so the orderer knows which key comes after it.
#[derive(Debug, Clone, Copy)]
struct Place {
    key: Key,
    n_chunks: u32,
    last_block: bool,
}

impl Place {
    fn next(&self) -> Key {
        let k = self.key;
        if k.chunk + 1 < self.n_chunks {
            Key {
                chunk: k.chunk + 1,
                ..k
            }
        } else if !self.last_block {
            Key {
                block: k.block + 1,
                chunk: 0,
                ..k
            }
        } else {
            Key {
                input: k.input + 1,
                block: 0,
                chunk: 0,
            }
        }
    }
}

struct Job {
    place: Place,
    target: usize,
    /// None for an RDB that yielded no blocks (keeps the ordering complete).
    block: Option<Arc<PooledBlock>>,
    range: Range<usize>,
}

struct Done {
    place: Place,
    block: Option<Arc<PooledBlock>>,
    reads: u64,
    out: ChunkOut,
}

struct WriteItem {
    piece: Piece,
    /// Held until written, so the block's buffer is not reused before then.
    _keep: Option<Arc<PooledBlock>>,
}

/// Wait for a free buffer, giving up if the run is being aborted.
fn take_buffer(pool: &Receiver<Vec<u8>>, abort: &AtomicBool) -> Option<Vec<u8>> {
    loop {
        if abort.load(Ordering::Relaxed) {
            return None;
        }
        match pool.recv_timeout(Duration::from_millis(100)) {
            Ok(b) => return Some(b),
            Err(RecvTimeoutError::Timeout) => continue,
            Err(RecvTimeoutError::Disconnected) => return None,
        }
    }
}

/// One block to read, in run order.
struct BlockTask {
    input: u32,
    block: u32,
    target: usize,
    /// None for an RDB with no blocks to read (keeps the ordering complete).
    file: Option<Arc<File>>,
    loc: Option<BlockLocation>,
    /// Reads to take from the block (fewer than it holds under --max-reads).
    take: usize,
    last_block: bool,
}

/// Index one input: read each block header in turn (each gives the next block's position)
/// and return the blocks to read. An input with nothing to read gets one empty task, so the
/// orderer still sees it.
fn index_file(
    idx: usize,
    input: &RdbInput,
    target: usize,
    max_reads: Option<u64>,
) -> Result<Vec<BlockTask>> {
    let file =
        File::open(&input.path).with_context(|| format!("opening {}", input.path.display()))?;
    let size = file.metadata()?.len();
    let file = Arc::new(file);
    let mut left = max_reads.unwrap_or(u64::MAX);
    let mut pos = 0u64;
    let mut tasks = Vec::new();
    while left > 0 && pos < size {
        let loc = locate_block(&file, pos)
            .with_context(|| format!("reading {}", input.path.display()))?;
        ensure!(
            loc.header.device == input.device,
            "{}: block header says device {} but the folder says device_{}",
            input.path.display(),
            loc.header.device,
            input.device
        );
        ensure!(
            loc.data_offset + loc.data_len as u64 <= size,
            "{}: truncated RDB block at byte {pos}",
            input.path.display()
        );
        let take = u64::from(loc.count).min(left) as usize;
        left -= take as u64;
        pos = loc.next;
        tasks.push(BlockTask {
            input: idx as u32,
            block: tasks.len() as u32,
            target,
            file: Some(file.clone()),
            loc: Some(loc),
            take,
            last_block: left == 0 || pos >= size,
        });
    }
    if tasks.is_empty() {
        tasks.push(BlockTask {
            input: idx as u32,
            block: 0,
            target,
            file: None,
            loc: None,
            take: 0,
            last_block: true,
        });
    }
    Ok(tasks)
}

/// Indexer thread: index whole files, many at once (a header read can take ~16 ms on network
/// or ZFS storage, so indexing one header after another would set the pace of the whole run).
/// Stays at most `INDEX_FILES_AHEAD` files ahead of the sequencer.
fn indexer_loop(
    inputs: &[RdbInput],
    target_of: &[usize],
    next: &AtomicUsize,
    released: &AtomicUsize,
    abort: &AtomicBool,
    indexed: &Sender<(usize, Vec<BlockTask>)>,
    max_reads: Option<u64>,
) -> Result<()> {
    loop {
        let idx = next.fetch_add(1, Ordering::Relaxed);
        let Some(input) = inputs.get(idx) else {
            return Ok(());
        };
        while idx >= released.load(Ordering::Relaxed) + INDEX_FILES_AHEAD {
            if abort.load(Ordering::Relaxed) {
                return Ok(());
            }
            std::thread::sleep(Duration::from_millis(5));
        }
        let tasks = index_file(idx, input, target_of[idx], max_reads)?;
        if indexed.send((idx, tasks)).is_err() {
            return Ok(());
        }
    }
}

/// Pass indexed blocks on to the readers in run order.
fn sequencer_loop(
    n_inputs: usize,
    indexed: &Receiver<(usize, Vec<BlockTask>)>,
    released: &AtomicUsize,
    tasks: &Sender<BlockTask>,
) {
    let mut waiting: BTreeMap<usize, Vec<BlockTask>> = BTreeMap::new();
    let mut want = 0usize;
    for (idx, file_tasks) in indexed.iter() {
        waiting.insert(idx, file_tasks);
        while let Some(file_tasks) = waiting.remove(&want) {
            for t in file_tasks {
                if tasks.send(t).is_err() {
                    return;
                }
            }
            want += 1;
            released.store(want, Ordering::Relaxed);
        }
        if want == n_inputs {
            return;
        }
    }
}

fn reader_loop(
    inputs: &[RdbInput],
    tasks: &Receiver<BlockTask>,
    pool: &Receiver<Vec<u8>>,
    home: &Sender<Vec<u8>>,
    abort: &AtomicBool,
    jobs: &Sender<Job>,
    name_fallback: &str,
) -> Result<()> {
    loop {
        // Buffer first, then block: see the module notes on deadlock.
        let Some(buf) = take_buffer(pool, abort) else {
            return Ok(());
        };
        let Ok(t) = tasks.recv() else {
            return Ok(());
        };
        let key = |chunk: u32| Key {
            input: t.input,
            block: t.block,
            chunk,
        };
        let (Some(file), Some(loc)) = (&t.file, &t.loc) else {
            home.send(buf).ok();
            let job = Job {
                place: Place {
                    key: key(0),
                    n_chunks: 1,
                    last_block: true,
                },
                target: t.target,
                block: None,
                range: 0..0,
            };
            if jobs.send(job).is_err() {
                return Ok(());
            }
            continue;
        };
        let path = &inputs[t.input as usize].path;
        let block =
            read_block(file, loc, buf).with_context(|| format!("reading {}", path.display()))?;
        ensure!(
            block.len() == loc.count as usize,
            "{}: block read count changed between index and read",
            path.display()
        );
        let n_chunks = t.take.div_ceil(CHUNK_READS).max(1);
        let prefix = name_prefix(&block.header, name_fallback);
        let pb = Arc::new(PooledBlock {
            block: Some(block),
            prefix,
            home: home.clone(),
        });
        for c in 0..n_chunks {
            let job = Job {
                place: Place {
                    key: key(c as u32),
                    n_chunks: n_chunks as u32,
                    last_block: t.last_block,
                },
                target: t.target,
                block: Some(pb.clone()),
                range: (c * CHUNK_READS).min(t.take)..((c + 1) * CHUNK_READS).min(t.take),
            };
            if jobs.send(job).is_err() {
                return Ok(());
            }
        }
    }
}

fn worker_loop(
    jobs: &Receiver<Job>,
    done: &Sender<Done>,
    abort: &AtomicBool,
    level: u32,
    min_length: usize,
    plan: Option<&DemuxPlan>,
) -> Result<()> {
    let mut comp = if level > 0 {
        Some(BgzfCompressor::new(level)?)
    } else {
        None
    };
    let mut compress = |raw: &[u8]| -> Result<Vec<u8>> {
        Ok(match comp.as_mut() {
            Some(c) => {
                let mut out = Vec::with_capacity(raw.len() / 3);
                c.compress(raw, &mut out)?;
                out
            }
            None => raw.to_vec(),
        })
    };
    let mut raw = Vec::new();
    let mut sc = plan.map(|p| DemuxScratch {
        raws: vec![Vec::new(); p.n_bins],
        counts: vec![(0, 0); p.n_bins],
        seq: Vec::new(),
        qual: Vec::new(),
        comment: Vec::new(),
        rseq: Vec::new(),
        rqual: Vec::new(),
    });
    for job in jobs.iter() {
        if abort.load(Ordering::Relaxed) {
            return Ok(());
        }
        let reads = job.range.len() as u64;
        let out = match (&job.block, plan, sc.as_mut()) {
            (Some(pb), None, _) => {
                let (written, too_short, bases) = format_chunk(
                    pb.block(),
                    &pb.prefix,
                    job.range.clone(),
                    min_length,
                    &mut raw,
                )?;
                ChunkOut {
                    pieces: vec![Piece {
                        target: job.target,
                        bytes: compress(&raw)?,
                        written,
                        bases,
                    }],
                    written,
                    too_short,
                    stats: None,
                }
            }
            (Some(pb), Some(p), Some(sc)) => {
                let mut stats = Box::new(DemuxStats::new(&p.dm.design));
                let (written, too_short) = demux_chunk(
                    p,
                    pb.block(),
                    &pb.prefix,
                    job.range.clone(),
                    min_length,
                    sc,
                    &mut stats,
                )?;
                let group = p.group_of[job.place.key.input as usize];
                let mut pieces = Vec::new();
                for (bin, r) in sc.raws.iter().enumerate() {
                    if r.is_empty() {
                        continue;
                    }
                    pieces.push(Piece {
                        target: bin * p.n_groups + group,
                        bytes: compress(r)?,
                        written: sc.counts[bin].0,
                        bases: sc.counts[bin].1,
                    });
                }
                ChunkOut {
                    pieces,
                    written,
                    too_short,
                    stats: Some(stats),
                }
            }
            _ => ChunkOut::default(),
        };
        let d = Done {
            place: job.place,
            block: job.block,
            reads,
            out,
        };
        if done.send(d).is_err() {
            return Ok(());
        }
    }
    Ok(())
}

fn writer_loop(
    mut mine: Vec<(usize, Target)>,
    items: &Receiver<WriteItem>,
    level: u32,
) -> Result<Vec<(usize, Target)>> {
    for item in items.iter() {
        let p = &item.piece;
        let t = mine
            .iter_mut()
            .find(|(i, _)| *i == p.target)
            .map(|(_, t)| t)
            .expect("target belongs to this writer");
        t.out
            .write_all(&p.bytes)
            .with_context(|| format!("writing {}", t.file_name))?;
        t.reads += p.written;
        t.bases += p.bases;
    }
    for (_, t) in &mut mine {
        if level > 0 {
            t.out.write_all(&EOF_BLOCK)?;
        }
        t.out
            .flush()
            .with_context(|| format!("writing {}", t.file_name))?;
    }
    Ok(mine)
}

/// Convert (or, with a `Demuxer`, demultiplex) the inputs into `out_dir`.
pub fn convert(
    inputs: &[RdbInput],
    out_dir: &Path,
    opts: &Options,
    demux: Option<&Demuxer>,
) -> Result<Outcome> {
    let (targets, target_of, plan) = match demux {
        None => {
            let (t, of) = make_targets(inputs, out_dir, opts)?;
            (t, of, None)
        }
        Some(dm) => {
            let (t, plan) = make_demux_targets(dm, inputs, out_dir, opts)?;
            (t, vec![0; inputs.len()], Some(plan))
        }
    };
    let plan = plan.as_ref();
    let mut demux_total = demux.map(|dm| DemuxStats::new(&dm.design));
    let n_targets = targets.len();
    let th = opts.threads;
    let n_readers = th.readers.max(1);
    let n_workers = th.workers.max(1);
    let n_writers = th.writers.clamp(1, n_targets.max(1));

    let mut groups: Vec<Vec<(usize, Target)>> = (0..n_writers).map(|_| Vec::new()).collect();
    for (i, t) in targets.into_iter().enumerate() {
        groups[i % n_writers].push((i, t));
    }

    let abort = AtomicBool::new(false);
    let mut stats = vec![InputStats::default(); inputs.len()];
    let mut first_header = None;
    let fail = |e: anyhow::Error| {
        abort.store(true, Ordering::Relaxed);
        e
    };

    let (task_tx, task_rx) = bounded::<BlockTask>(INDEX_AHEAD);
    let (indexed_tx, indexed_rx) = unbounded::<(usize, Vec<BlockTask>)>();
    let next_file = AtomicUsize::new(0);
    let released = AtomicUsize::new(0);
    let (pool_tx, pool_rx) = unbounded::<Vec<u8>>();
    for _ in 0..n_readers * BUFFERS_PER_READER {
        pool_tx.send(Vec::new())?;
    }
    let (job_tx, job_rx) = unbounded::<Job>();
    let (done_tx, done_rx) = unbounded::<Done>();
    let write_txs: Vec<Sender<WriteItem>>;
    let mut write_rxs = Vec::new();
    {
        let mut txs = Vec::new();
        for _ in 0..n_writers {
            let (tx, rx) = bounded::<WriteItem>(256);
            txs.push(tx);
            write_rxs.push(rx);
        }
        write_txs = txs;
    }

    let (order_result, results, written_groups) = std::thread::scope(|scope| {
        let indexers: Vec<_> = (0..INDEXERS.min(inputs.len().max(1)))
            .map(|_| {
                let indexed_tx = indexed_tx.clone();
                let (abort, target_of, next_file, released) =
                    (&abort, &target_of, &next_file, &released);
                scope.spawn(move || {
                    indexer_loop(
                        inputs,
                        target_of,
                        next_file,
                        released,
                        abort,
                        &indexed_tx,
                        opts.max_reads,
                    )
                    .inspect_err(|_e| {
                        abort.store(true, Ordering::Relaxed);
                    })
                })
            })
            .collect();
        drop(indexed_tx);
        {
            let released = &released;
            scope.spawn(move || sequencer_loop(inputs.len(), &indexed_rx, released, &task_tx));
        }
        let readers: Vec<_> = (0..n_readers)
            .map(|_| {
                let (job_tx, task_rx, pool_rx, pool_tx) = (
                    job_tx.clone(),
                    task_rx.clone(),
                    pool_rx.clone(),
                    pool_tx.clone(),
                );
                let abort = &abort;
                scope.spawn(move || {
                    reader_loop(
                        inputs,
                        &task_rx,
                        &pool_rx,
                        &pool_tx,
                        abort,
                        &job_tx,
                        &opts.name_fallback,
                    )
                    .inspect_err(|_e| {
                        abort.store(true, Ordering::Relaxed);
                    })
                })
            })
            .collect();
        drop(task_rx);
        drop(pool_rx);
        drop(pool_tx);
        drop(job_tx);
        let workers: Vec<_> = (0..n_workers)
            .map(|_| {
                let (job_rx, done_tx, abort) = (job_rx.clone(), done_tx.clone(), &abort);
                scope.spawn(move || {
                    worker_loop(&job_rx, &done_tx, abort, opts.level, opts.min_length, plan)
                        .inspect_err(|_e| {
                            abort.store(true, Ordering::Relaxed);
                        })
                })
            })
            .collect();
        drop(job_rx);
        drop(done_tx);
        let writers: Vec<_> = groups
            .into_iter()
            .zip(write_rxs)
            .map(|(mine, rx)| {
                let abort = &abort;
                scope.spawn(move || {
                    writer_loop(mine, &rx, opts.level).inspect_err(|_e| {
                        abort.store(true, Ordering::Relaxed);
                    })
                })
            })
            .collect();

        // Orderer: release chunks strictly in run order.
        let order_result = (|| -> Result<()> {
            let n_inputs = inputs.len() as u32;
            let mut expect = Key {
                input: 0,
                block: 0,
                chunk: 0,
            };
            let mut pending: BTreeMap<Key, Done> = BTreeMap::new();
            for d in done_rx.iter() {
                pending.insert(d.place.key, d);
                while let Some(d) = pending.remove(&expect) {
                    let s = &mut stats[d.place.key.input as usize];
                    if let Some(pb) = &d.block {
                        if d.place.key.chunk == 0 {
                            s.blocks += 1;
                        }
                        if first_header.is_none() {
                            first_header = Some(pb.block().header.clone());
                        }
                    }
                    s.reads += d.reads;
                    s.written += d.out.written;
                    s.too_short += d.out.too_short;
                    if let (Some(total), Some(st)) = (demux_total.as_mut(), &d.out.stats) {
                        total.merge(st);
                    }
                    expect = d.place.next();
                    for piece in d.out.pieces {
                        let w = piece.target % n_writers;
                        let item = WriteItem {
                            piece,
                            _keep: d.block.clone(),
                        };
                        write_txs[w]
                            .send(item)
                            .map_err(|_| anyhow!("an output writer stopped"))?;
                    }
                }
            }
            if expect.input != n_inputs {
                bail!("conversion stopped before the end of the input");
            }
            Ok(())
        })()
        .map_err(fail);
        drop(write_txs);

        let mut results: Vec<Result<()>> = Vec::new();
        for h in indexers {
            results.push(h.join().expect("indexer thread panicked"));
        }
        for h in readers {
            results.push(h.join().expect("reader thread panicked"));
        }
        for h in workers {
            results.push(h.join().expect("worker thread panicked"));
        }
        let mut written_groups = Vec::new();
        for h in writers {
            match h.join().expect("writer thread panicked") {
                Ok(g) => written_groups.push(g),
                Err(e) => results.push(Err(e)),
            }
        }
        (order_result, results, written_groups)
    });

    // Report the first real error (a thread failure explains an early stop of the orderer).
    for r in results {
        r?;
    }
    order_result?;

    let mut targets: Vec<(usize, Target)> = written_groups.into_iter().flatten().collect();
    targets.sort_by_key(|(i, _)| *i);
    ensure!(targets.len() == n_targets, "lost an output file");
    Ok(Outcome {
        targets: targets.into_iter().map(|(_, t)| t).collect(),
        inputs: stats,
        target_of,
        first_header,
        demux: demux_total,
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
        ("git_commit", env!("RDB_CONVERT_GIT_COMMIT").into()),
        ("command", info.command.clone()),
        ("run_name", h.map_or(String::new(), |h| h.run_name.clone())),
        (
            "rdb_software_version",
            h.map_or(String::new(), |h| h.software_version.clone()),
        ),
        (
            "read_name_fields",
            match h {
                Some(h) => match crate::rdb::run_name_fields(&h.run_name) {
                    Some(f) => format!("{f} (from the RDB run name)"),
                    None => format!(
                        "{} (RDB run name '{}' has no date_instrument_Q_R fields)",
                        opts.name_fallback, h.run_name
                    ),
                },
                None => String::new(),
            },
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

/// Demultiplexing reports: bcl-convert-style `Demultiplex_Stats.csv` (replacing the plain
/// one), `demux_samples.tsv`, `undetermined.tsv`, `structures.tsv`, and a copy of the config.
pub fn write_demux_reports(
    out_dir: &Path,
    outcome: &Outcome,
    dm: &Demuxer,
    lane: u32,
) -> Result<()> {
    use crate::demux::{LEAD_BINS, REASONS, Reason};
    let rep = out_dir.join("Reports");
    let d = &dm.design;
    let Some(st) = &outcome.demux else {
        return Ok(());
    };
    let total: u64 = st.reasons.iter().sum();
    let undetermined = total - st.reasons[0];
    let pct = |a: u64, b: u64| if b > 0 { a as f64 / b as f64 } else { 0.0 };
    let sheet_index = |s: &crate::config::Sample| -> String {
        match (&s.sheet_index[1], &s.sheet_index[0]) {
            (Some(i7), Some(i5)) => format!("{i7}-{i5}"),
            (Some(i7), None) => i7.clone(),
            (None, Some(i5)) => i5.clone(),
            (None, None) => String::new(),
        }
    };

    let mut f = BufWriter::new(File::create(rep.join("Demultiplex_Stats.csv"))?);
    writeln!(
        f,
        "Lane,SampleID,Index,# Reads,# Perfect Index Reads,# One Mismatch Index Reads,\
         # Two Mismatch Index Reads,% Reads,% Perfect Index Reads,% One Mismatch Index Reads,\
         % Two Mismatch Index Reads"
    )?;
    for (s, x) in d.samples.iter().zip(&st.samples) {
        writeln!(
            f,
            "{lane},{},{},{},{},{},{},{:.4},{:.4},{:.4},{:.4}",
            s.id,
            sheet_index(s),
            x.reads,
            x.perfect,
            x.one_mismatch,
            x.two_plus,
            pct(x.reads, total),
            pct(x.perfect, x.reads),
            pct(x.one_mismatch, x.reads),
            pct(x.two_plus, x.reads)
        )?;
    }
    writeln!(
        f,
        "{lane},Undetermined,,{undetermined},0,0,0,{:.4},0.0000,0.0000,0.0000",
        pct(undetermined, total)
    )?;
    f.flush()?;

    let mut f = BufWriter::new(File::create(rep.join("demux_samples.tsv"))?);
    writeln!(
        f,
        "project\tsample_id\tsample_name\ts_num\tstructure\ti5_sheet\ti5_in_read\ti7_sheet\t\
         i7_in_read\treads\tpct_of_run\tfull\tpartial\tpct_full\twritten\twritten_bases\t\
         too_short\tpartial_not_written\tperfect_index\tone_mismatch\ttwo_plus_mismatch\t\
         by_all_indexes\tby_i5_only\tby_i7_only\tadapter_3p_expected\tadapter_3p_other\t\
         mean_insert_length\treverse_strand\tindex_mismatches\tclipped_start\tfive_prime_missing\tfull_end_anchored\topen"
    )?;
    for (s, x) in d.samples.iter().zip(&st.samples) {
        let opt = |o: &Option<String>| o.clone().unwrap_or_default();
        let opt_b = |o: &Option<Vec<u8>>| {
            o.as_ref()
                .map(|v| String::from_utf8_lossy(v).into_owned())
                .unwrap_or_default()
        };
        writeln!(
            f,
            "{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{:.4}\t{}\t{}\t{:.4}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{:.1}\t{}\t{}\t{}\t{}\t{}\t{}",
            d.projects[s.project].name,
            s.id,
            s.name,
            s.s_num,
            d.structures[s.structure].name,
            opt(&s.sheet_index[0]),
            opt_b(&s.index[0]),
            opt(&s.sheet_index[1]),
            opt_b(&s.index[1]),
            x.reads,
            pct(x.reads, total),
            x.full,
            x.partial,
            pct(x.full, x.reads),
            x.written,
            x.written_bases,
            x.too_short,
            x.partial_not_written,
            x.perfect,
            x.one_mismatch,
            x.two_plus,
            x.by_all,
            x.by_i5_only,
            x.by_i7_only,
            x.adapter_expected,
            x.adapter_other,
            pct(x.insert_bases, x.reads),
            x.reverse,
            s.mismatches,
            x.clipped,
            x.five_missing,
            x.end_anchored,
            x.open
        )?;
    }
    f.flush()?;

    let mut f = BufWriter::new(File::create(rep.join("undetermined.tsv"))?);
    writeln!(f, "reason\treads\tpct_of_run\tdescription")?;
    for (i, r) in REASONS.iter().enumerate() {
        if *r == Reason::Assigned {
            continue;
        }
        writeln!(
            f,
            "{}\t{}\t{:.4}\t{}",
            r.name(),
            st.reasons[i],
            pct(st.reasons[i], total),
            r.describe()
        )?;
    }
    writeln!(
        f,
        "written\t{}\t{:.4}\tundetermined reads written (untrimmed)",
        st.undetermined_written,
        pct(st.undetermined_written, total)
    )?;
    writeln!(
        f,
        "too_short\t{}\t{:.4}\tundetermined reads shorter than --min-length, not written",
        st.undetermined_too_short,
        pct(st.undetermined_too_short, total)
    )?;
    f.flush()?;

    let mut f = BufWriter::new(File::create(rep.join("structures.tsv"))?);
    let lead_cols: Vec<String> = (0..=LEAD_BINS)
        .map(|i| {
            if i == LEAD_BINS {
                format!("lead_{i}plus")
            } else {
                format!("lead_{i}")
            }
        })
        .collect();
    writeln!(
        f,
        "structure\ttemplate\treverse_template\treads\tpct_of_run\tassigned\tfull\tpartial\t\
         pct_full\treverse_strand\t{}\ti5_chance\ti7_chance\ti5_exact_alone\ti7_exact_alone\topen",
        lead_cols.join("\t")
    )?;
    for ((s, x), fx) in d.structures.iter().zip(&st.structures).zip(&dm.fast) {
        let ch = |k: usize| fx.chance[k].map_or(String::new(), |c| format!("{c:.4}"));
        writeln!(
            f,
            "{}\t{}\t{}\t{}\t{:.4}\t{}\t{}\t{}\t{:.4}\t{}\t{}\t{}\t{}\t{}\t{}\t{}",
            s.name,
            s.template.text,
            s.reverse.as_ref().map_or("", |t| t.text.as_str()),
            x.reads,
            pct(x.reads, total),
            x.assigned,
            x.full,
            x.partial,
            pct(x.full, x.reads),
            x.reverse,
            x.lead
                .iter()
                .map(|v| v.to_string())
                .collect::<Vec<_>>()
                .join("\t"),
            ch(0),
            ch(1),
            fx.dense[0],
            fx.dense[1],
            x.open
        )?;
    }
    f.flush()?;

    // 1 bp read-length histograms of every classified read (before length filters); zero rows omitted.
    let mut f = BufWriter::new(File::create(rep.join("read_lengths.tsv"))?);
    writeln!(
        f,
        "project\tsample_id\tlength_kind\tread_class\tlength\treads"
    )?;
    let mut rows = |project: &str, id: &str, kind: &str, class: &str, v: &[u64]| -> Result<()> {
        for (len, n) in v.iter().enumerate() {
            if *n > 0 {
                writeln!(f, "{project}\t{id}\t{kind}\t{class}\t{len}\t{n}")?;
            }
        }
        Ok(())
    };
    for (s, h) in d.samples.iter().zip(&st.lengths) {
        let project = &d.projects[s.project].name;
        for (kind, hs) in [("raw", &h.raw), ("trimmed", &h.trimmed)] {
            for (class, k) in [("full", 1), ("partial", 0), ("open", 2)] {
                rows(project, &s.id, kind, class, &hs[k])?;
            }
        }
    }
    rows(
        "",
        "Undetermined",
        "raw",
        "all",
        &st.lengths[d.samples.len()].raw[0],
    )?;
    drop(rows);
    f.flush()?;

    let mut f = BufWriter::new(File::create(rep.join("index_orientation.tsv"))?);
    writeln!(
        f,
        "project\tslot\tsetting\tused\treads_checked\treads_as_written\treads_revcomp"
    )?;
    for p in &d.projects {
        for (k, slot) in [(0, "i5"), (1, "i7")] {
            if !d
                .samples
                .iter()
                .any(|s| d.projects[s.project].name == p.name && s.index[k].is_some())
            {
                continue;
            }
            let v = dm.votes.iter().find(|v| {
                d.projects[v.project].name == p.name && crate::config::slot_ix(v.slot) == k
            });
            let (n, a, r) = v.map_or((String::new(), String::new(), String::new()), |v| {
                (
                    v.reads.to_string(),
                    v.as_written.to_string(),
                    v.revcomp.to_string(),
                )
            });
            writeln!(
                f,
                "{}\t{slot}\t{}\t{}\t{n}\t{a}\t{r}",
                p.name,
                if p.auto[k] {
                    "auto"
                } else {
                    p.orientation[k].name()
                },
                match v {
                    Some(v) if v.fallback => "as_written (too few reads to tell)",
                    _ => p.orientation[k].name(),
                }
            )?;
        }
    }
    f.flush()?;

    std::fs::write(rep.join("rdb-convert.toml"), &d.text)?;
    Ok(())
}

/// A batch of raw FASTQ records, packed: names, sequences and qualities back to back.
struct FqBatch {
    file: usize,
    seq_no: u32,
    data: Vec<u8>,
    /// Per record: end of name, end of sequence, end of qualities (offsets into `data`).
    recs: Vec<(u32, u32, u32)>,
}

/// A demultiplexed batch: per target, compressed bytes and counts.
struct FqDone {
    file: usize,
    seq_no: u32,
    pieces: Vec<(usize, Vec<u8>, u64, u64)>,
    stats: InputStats,
    demux: DemuxStats,
}

/// Read one FASTQ into batches. Returns the number of batches sent.
fn read_fastq_batches(
    input: &RdbInput,
    file: usize,
    max_reads: Option<u64>,
    jobs: &Sender<FqBatch>,
    abort: &AtomicBool,
) -> Result<u32> {
    use std::io::BufRead;
    let path = &input.path;
    let f = File::open(path).with_context(|| format!("opening {}", path.display()))?;
    let mut rd: Box<dyn BufRead> = if path.extension().is_some_and(|e| e == "gz") {
        Box::new(std::io::BufReader::with_capacity(
            4 << 20,
            flate2::read::MultiGzDecoder::new(std::io::BufReader::with_capacity(4 << 20, f)),
        ))
    } else {
        Box::new(std::io::BufReader::with_capacity(4 << 20, f))
    };
    let limit = max_reads.unwrap_or(u64::MAX);
    let mut reads = 0u64;
    let mut seq_no = 0u32;
    let mut plus = Vec::new();
    loop {
        let mut b = FqBatch {
            file,
            seq_no,
            data: Vec::with_capacity(CHUNK_READS * 600),
            recs: Vec::with_capacity(CHUNK_READS),
        };
        while b.recs.len() < CHUNK_READS && reads < limit {
            let start = b.data.len();
            if rd.read_until(b'\n', &mut b.data)? == 0 {
                break;
            }
            let trim = |d: &mut Vec<u8>, from: usize| {
                while d.len() > from && matches!(d.last(), Some(b'\n' | b'\r')) {
                    d.pop();
                }
            };
            trim(&mut b.data, start);
            ensure!(
                b.data.get(start) == Some(&b'@'),
                "{}: malformed FASTQ record after {reads} reads",
                path.display()
            );
            // Name: first word without '@'.
            let end = b.data[start..]
                .iter()
                .position(|c| c.is_ascii_whitespace())
                .map_or(b.data.len(), |p| start + p);
            b.data.truncate(end);
            b.data.remove(start);
            let name_end = b.data.len();
            rd.read_until(b'\n', &mut b.data)?;
            trim(&mut b.data, name_end);
            b.data[name_end..].make_ascii_uppercase();
            let seq_end = b.data.len();
            plus.clear();
            rd.read_until(b'\n', &mut plus)?;
            rd.read_until(b'\n', &mut b.data)?;
            trim(&mut b.data, seq_end);
            let qual_end = b.data.len();
            ensure!(
                qual_end - seq_end == seq_end - name_end,
                "{}: sequence and quality lengths differ after {reads} reads",
                path.display()
            );
            b.recs
                .push((name_end as u32, seq_end as u32, qual_end as u32));
            reads += 1;
        }
        if b.recs.is_empty() {
            break;
        }
        let full = b.recs.len() == CHUNK_READS;
        if jobs.send(b).is_err() || abort.load(Ordering::Relaxed) {
            bail!("stopped");
        }
        seq_no += 1;
        if !full || reads >= limit {
            break;
        }
    }
    Ok(seq_no)
}

fn demux_fastq_batch(
    plan: &DemuxPlan,
    b: &FqBatch,
    min_length: usize,
    comp: &mut Option<BgzfCompressor>,
    sc: &mut DemuxScratch,
) -> Result<FqDone> {
    let mut demux = DemuxStats::new(&plan.dm.design);
    let mut stats = InputStats::default();
    for r in sc.raws.iter_mut() {
        r.clear();
    }
    sc.counts.iter_mut().for_each(|c| *c = (0, 0));
    let mut start = 0usize;
    for &(ne, se, qe) in &b.recs {
        let (ne, se, qe) = (ne as usize, se as usize, qe as usize);
        sc.seq.clear();
        sc.seq.extend_from_slice(&b.data[ne..se]);
        sc.qual.clear();
        sc.qual.extend_from_slice(&b.data[se..qe]);
        let (w, s) = demux_read(plan, "", &b.data[start..ne], min_length, sc, &mut demux);
        stats.reads += 1;
        stats.written += w;
        stats.too_short += s;
        start = qe;
    }
    let group = plan.group_of[b.file];
    let mut pieces = Vec::new();
    for (bin, raw) in sc.raws.iter().enumerate() {
        if raw.is_empty() {
            continue;
        }
        let bytes = match comp.as_mut() {
            Some(c) => {
                let mut out = Vec::with_capacity(raw.len() / 3);
                c.compress(raw, &mut out)?;
                out
            }
            None => raw.clone(),
        };
        pieces.push((
            bin * plan.n_groups + group,
            bytes,
            sc.counts[bin].0,
            sc.counts[bin].1,
        ));
    }
    Ok(FqDone {
        file: b.file,
        seq_no: b.seq_no,
        pieces,
        stats,
        demux,
    })
}

/// Demultiplex raw SBX FASTQ files (e.g. `PrimaryAnalysis_*.fastq.gz`). Gzip streams are
/// sequential, so one reader thread per file cuts it into batches; a shared pool of workers
/// demultiplexes and compresses them; a collector writes each file's output, in batch order,
/// to per-target part files, which are joined in input order at the end. The output does not
/// depend on the thread count.
pub fn convert_fastq(
    inputs: &[RdbInput],
    out_dir: &Path,
    opts: &Options,
    dm: &Demuxer,
) -> Result<Outcome> {
    let (mut targets, plan) = make_demux_targets(dm, inputs, out_dir, opts)?;
    let n_targets = targets.len();
    let parts_dir = out_dir.join(".rdb-convert-parts");
    std::fs::create_dir_all(&parts_dir)?;
    let abort = AtomicBool::new(false);
    let next_file = AtomicUsize::new(0);
    let n_readers = opts.threads.readers.clamp(1, inputs.len().max(1));
    let n_workers = opts.threads.workers.max(1);
    let (job_tx, job_rx) = bounded::<FqBatch>(n_workers * 2);
    let (done_tx, done_rx) = bounded::<FqDone>(n_workers * 2);
    // Batches per file, once its reader is finished.
    let totals: Vec<std::sync::Mutex<Option<u32>>> =
        inputs.iter().map(|_| std::sync::Mutex::new(None)).collect();
    type Parts = Vec<Option<(BufWriter<File>, std::path::PathBuf, u64, u64)>>;
    type Closed = Vec<(usize, std::path::PathBuf, u64, u64)>;

    let (results, collected) = std::thread::scope(|scope| {
        let mut handles = Vec::new();
        for _ in 0..n_readers {
            let job_tx = job_tx.clone();
            let (abort, next_file, totals) = (&abort, &next_file, &totals);
            handles.push(scope.spawn(move || -> Result<()> {
                loop {
                    let i = next_file.fetch_add(1, Ordering::Relaxed);
                    if i >= inputs.len() {
                        return Ok(());
                    }
                    let n = read_fastq_batches(&inputs[i], i, opts.max_reads, &job_tx, abort)
                        .with_context(|| format!("{}", inputs[i].path.display()))
                        .inspect_err(|_| abort.store(true, Ordering::Relaxed))?;
                    *totals[i].lock().unwrap() = Some(n);
                }
            }));
        }
        drop(job_tx);
        for _ in 0..n_workers {
            let (job_rx, done_tx, abort, plan) = (job_rx.clone(), done_tx.clone(), &abort, &plan);
            handles.push(scope.spawn(move || -> Result<()> {
                let mut comp = if opts.level > 0 {
                    Some(BgzfCompressor::new(opts.level)?)
                } else {
                    None
                };
                let mut sc = DemuxScratch {
                    raws: vec![Vec::new(); plan.n_bins],
                    counts: vec![(0, 0); plan.n_bins],
                    seq: Vec::new(),
                    qual: Vec::new(),
                    comment: Vec::new(),
                    rseq: Vec::new(),
                    rqual: Vec::new(),
                };
                for b in job_rx.iter() {
                    let d = demux_fastq_batch(plan, &b, opts.min_length, &mut comp, &mut sc)
                        .inspect_err(|_| abort.store(true, Ordering::Relaxed))?;
                    if done_tx.send(d).is_err() {
                        return Ok(());
                    }
                }
                Ok(())
            }));
        }
        drop(job_rx);
        drop(done_tx);
        // Collector: per file, write batches in order to that file's part files.
        let collected = (|| -> Result<(Vec<InputStats>, DemuxStats, Vec<Closed>)> {
            let mut stats = vec![InputStats::default(); inputs.len()];
            let mut demux = DemuxStats::new(&dm.design);
            let mut parts: Vec<Parts> = (0..inputs.len())
                .map(|_| (0..n_targets).map(|_| None).collect())
                .collect();
            let mut next = vec![0u32; inputs.len()];
            let mut closed: Vec<Vec<(usize, std::path::PathBuf, u64, u64)>> =
                vec![Vec::new(); inputs.len()];
            let mut pending: BTreeMap<(usize, u32), FqDone> = BTreeMap::new();
            for d in done_rx.iter() {
                let f = d.file;
                pending.insert((f, d.seq_no), d);
                while let Some(d) = pending.remove(&(f, next[f])) {
                    next[f] += 1;
                    let s = &mut stats[f];
                    s.reads += d.stats.reads;
                    s.written += d.stats.written;
                    s.too_short += d.stats.too_short;
                    demux.merge(&d.demux);
                    for (t, bytes, reads, bases) in d.pieces {
                        if parts[f][t].is_none() {
                            let p = parts_dir.join(format!("{t:05}_{f:06}.part"));
                            let w = BufWriter::with_capacity(1 << 20, File::create(&p)?);
                            parts[f][t] = Some((w, p, 0, 0));
                        }
                        let (w, _, r, b) = parts[f][t].as_mut().unwrap();
                        w.write_all(&bytes)?;
                        *r += reads;
                        *b += bases;
                    }
                }
                // A finished file: close its part files (keeps open files few).
                if *totals[f].lock().unwrap() == Some(next[f]) {
                    for slot in parts[f].iter_mut().flatten() {
                        slot.0.flush()?;
                    }
                    closed[f] = std::mem::take(&mut parts[f])
                        .into_iter()
                        .enumerate()
                        .filter_map(|(t, x)| x.map(|(_, p, r, b)| (t, p, r, b)))
                        .collect();
                }
            }
            for (f, n) in next.iter().enumerate() {
                let total = *totals[f].lock().unwrap();
                ensure!(
                    total == Some(*n) && pending.is_empty(),
                    "stopped before every input was read"
                );
                stats[f].blocks = 1;
                for (t, slot) in std::mem::take(&mut parts[f]).into_iter().enumerate() {
                    if let Some((mut w, p, r, b)) = slot {
                        w.flush()?;
                        closed[f].push((t, p, r, b));
                    }
                }
                closed[f].sort_by_key(|x| x.0);
            }
            Ok((stats, demux, closed))
        })()
        .inspect_err(|_| abort.store(true, Ordering::Relaxed));
        let results: Vec<Result<()>> = handles
            .into_iter()
            .map(|h| h.join().expect("thread panicked"))
            .collect();
        (results, collected)
    });
    for r in results {
        r?;
    }
    let (stats, total, parts) = collected?;
    // Join parts in input order.
    for file_parts in parts {
        for (t, p, r, b) in file_parts {
            {
                let tg = &mut targets[t];
                let mut f = File::open(&p)?;
                std::io::copy(&mut f, &mut tg.out)
                    .with_context(|| format!("writing {}", tg.file_name))?;
                std::fs::remove_file(&p)?;
                tg.reads += r;
                tg.bases += b;
            }
        }
    }
    for tg in &mut targets {
        if opts.level > 0 {
            tg.out.write_all(&EOF_BLOCK)?;
        }
        tg.out.flush()?;
    }
    std::fs::remove_dir(&parts_dir).ok();
    Ok(Outcome {
        targets,
        inputs: stats,
        target_of: vec![0; inputs.len()],
        first_header: None,
        demux: Some(total),
    })
}
