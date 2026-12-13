use anyhow::{Context, Result, bail};
use clap::Parser;
use std::path::PathBuf;
use std::time::Instant;

use rdb_convert::config::{Design, slot_ix};
use rdb_convert::convert::{
    Layout, Options, RunInfo, Threads, convert, convert_fastq, prepare_output, write_demux_reports,
    write_reports,
};
use rdb_convert::demux::Demuxer;
use rdb_convert::rdb::RdbReader;
use rdb_convert::rdb::{PLACEHOLDER_FIELDS, run_name_fields};
use rdb_convert::run::{Naming, RdbInput, discover, is_fastq, read_summary};

/// Convert a Roche SBX simplex run (RDB files) to FASTQ, bcl-convert style.
///
/// Without --config every read goes to `Undetermined_S0_L{lane}_SBX_001.fastq.gz`, as
/// bcl-convert does. With --config (a run TOML: read structures, projects, samples) reads are
/// demultiplexed into `<Project>/<Sample>_S<n>_L{lane}_SBX_001.fastq.gz`, trimmed to the
/// insert. Files are BGZF-compressed gzip and identical on every run.
#[derive(Parser)]
#[command(version = concat!(env!("CARGO_PKG_VERSION"), " (", env!("RDB_CONVERT_GIT_COMMIT"), ")"), about)]
struct Cli {
    /// A run folder (the one holding `capture/`), or individual PrimaryAnalysis_*.rdb files.
    /// With --config, defaults to the config's `run.input`.
    inputs: Vec<PathBuf>,
    /// Output folder. Must be empty unless --force. With --config, defaults to `run.output`.
    #[arg(short, long)]
    output_dir: Option<PathBuf>,
    /// Run TOML with read structures, projects and samples: demultiplex.
    #[arg(short, long)]
    config: Option<PathBuf>,
    /// Check the config and print what it resolves to, then stop. With an `auto` index
    /// orientation, reads a sample of the run to decide it (if the run can be found).
    #[arg(long, requires = "config")]
    check: bool,
    /// Reads sampled from the start of the run to decide `auto` index orientations.
    #[arg(long, default_value_t = 200_000)]
    orientation_reads: usize,
    /// Write into a non-empty output folder, replacing files of the same name.
    #[arg(long)]
    force: bool,
    /// Lane number for file names. Default: read from the run's *.summary.json.
    #[arg(long)]
    lane: Option<u32>,
    /// One file per device (GPU): adds `_D01`..`_D04` to file names.
    #[arg(long, conflicts_with = "per_rdb")]
    split_by_device: bool,
    /// Name files `_R1_` like bcl-convert instead of `_SBX_`.
    #[arg(long)]
    illumina_names: bool,
    /// Debugging: one FASTQ per input RDB (`device_N_PrimaryAnalysis_NNNNNN.fastq.gz`), for
    /// comparison with XOOS `raw_failed`.
    #[arg(long)]
    per_rdb: bool,
    /// Drop reads shorter than this many bases (XOOS uses 50). 0 keeps every read.
    #[arg(long, default_value_t = 0)]
    min_length: usize,
    /// Read at most N reads from each RDB (for quick tests).
    #[arg(long)]
    max_reads: Option<u64>,
    /// Compression level 1-9 (XOOS and bcl-convert default to 1); 0 writes plain .fastq.
    #[arg(long, default_value_t = 1, value_parser = clap::value_parser!(u32).range(0..=9))]
    gzip_level: u32,
    /// Worker threads that format and compress reads (default: all cores).
    #[arg(short, long)]
    threads: Option<usize>,
    /// Threads reading RDB files, each working on a different file. Reading from network or
    /// ZFS storage gets faster with more parallel streams (measured up to 16).
    #[arg(long, default_value_t = 16)]
    reader_threads: usize,
    /// Threads writing output files (each output file is written by one of them).
    #[arg(long, default_value_t = 8)]
    writer_threads: usize,
}

fn main() -> Result<()> {
    let cli = Cli::parse();
    let t0 = Instant::now();

    let design = cli.config.as_deref().map(Design::load).transpose()?;
    let input_paths: Vec<PathBuf> = match (&cli.inputs[..], &design) {
        // --check validates a config before the run exists: a missing run folder is not an error.
        ([], Some(d)) if cli.check && d.input.as_ref().is_none_or(|p| !p.exists()) => {
            if let Some(p) = &d.input {
                eprintln!(
                    "note: run.input {} not found; checking the config alone",
                    p.display()
                );
            }
            Vec::new()
        }
        ([], Some(d)) => match &d.input {
            Some(p) => vec![p.clone()],
            None => bail!("no inputs: give a run folder or set run.input in the config"),
        },
        ([], None) => bail!("no inputs: give a run folder or RDB files"),
        (given, _) => given.to_vec(),
    };
    let found = if input_paths.is_empty() {
        None
    } else {
        Some(discover(&input_paths)?)
    };
    let demuxer = match design {
        Some(d) if !d.auto_slots().is_empty() => match &found {
            Some((inputs, _)) => {
                let reads = sample_reads(inputs, cli.orientation_reads)?;
                let dm = Demuxer::with_auto_orientation(d, &reads)?;
                for v in &dm.votes {
                    if v.fallback {
                        eprintln!(
                            "WARNING: {} {}: too few reads to tell the orientation ({} as written, \
                             {} reverse-complemented in {} reads); using as_written. Set it in \
                             the TOML if this project matters, or raise --orientation-reads.",
                            dm.design.projects[v.project].name,
                            v.slot.name(),
                            v.as_written,
                            v.revcomp,
                            v.reads
                        );
                        continue;
                    }
                    eprintln!(
                        "{} {} orientation: {} ({} of {} reads match as written, {} reverse-complemented)",
                        dm.design.projects[v.project].name,
                        v.slot.name(),
                        dm.design.projects[v.project].orientation[slot_ix(v.slot)].name(),
                        v.as_written,
                        v.reads,
                        v.revcomp
                    );
                }
                Some(dm)
            }
            None if cli.check => {
                print_design(&d);
                eprintln!(
                    "note: auto index orientations are decided from the run's reads; shown as \
                     as_written until then"
                );
                return Ok(());
            }
            None => {
                print_design(&d);
                bail!("auto index orientation needs reads: give the run (or set run.input)")
            }
        },
        Some(d) => Some(Demuxer::new(d)),
        None => None,
    };
    if let Some(dm) = &demuxer {
        for n in &dm.design.notes {
            eprintln!("note: {n}");
        }
        print_index_chance(dm);
    }
    if cli.check {
        print_design(&demuxer.as_ref().unwrap().design);
        return Ok(());
    }

    let (inputs, run_dir) = found.expect("inputs present");
    let summary = match &run_dir {
        Some(d) => read_summary(d)?,
        None => Default::default(),
    };
    let config_lane = demuxer.as_ref().and_then(|dm| dm.design.lane);
    let (lane, lane_source) = match (cli.lane.or(config_lane), summary.lane) {
        (Some(l), _) if cli.lane.is_some() => (l, "--lane".to_string()),
        (Some(l), _) => (l, "config run.lane".to_string()),
        (None, Some(l)) => (
            l,
            summary
                .path
                .as_ref()
                .map_or("summary.json".into(), |p| p.display().to_string()),
        ),
        (None, None) if cli.per_rdb => (0, "not needed (--per-rdb)".into()),
        (None, None) => bail!(
            "could not find the lane: no *.summary.json with a sensor-module lane next to \
             capture/. Pass --lane N."
        ),
    };

    let opts = Options {
        min_length: cli.min_length,
        max_reads: cli.max_reads,
        level: cli.gzip_level,
        layout: if cli.per_rdb {
            Layout::PerRdb
        } else if cli.split_by_device {
            Layout::ByDevice
        } else {
            Layout::Merged
        },
        naming: Naming {
            illumina: cli.illumina_names,
            gzip: cli.gzip_level > 0,
        },
        lane,
        threads: Threads {
            readers: cli.reader_threads,
            workers: cli
                .threads
                .unwrap_or_else(|| std::thread::available_parallelism().map_or(8, |n| n.get())),
            writers: cli.writer_threads,
        },
        // Used only when an RDB's own run name lacks date/instrument/queue/run fields: take
        // them from the run folder name, else write XOOS's placeholders.
        name_fallback: run_dir
            .as_ref()
            .and_then(|d| d.file_name())
            .and_then(|n| run_name_fields(&n.to_string_lossy()))
            .unwrap_or_else(|| PLACEHOLDER_FIELDS.to_string()),
    };

    let output_dir = match (&cli.output_dir, &demuxer) {
        (Some(o), _) => o.clone(),
        (None, Some(dm)) if dm.design.output.is_some() => dm.design.output.clone().unwrap(),
        _ => bail!("no output folder: pass -o (or set run.output in the config)"),
    };
    prepare_output(&output_dir, cli.force)?;
    eprintln!(
        "{} RDB files, lane {lane} ({lane_source}); threads: {} readers, {} workers, {} writers",
        inputs.len(),
        opts.threads.readers,
        opts.threads.workers,
        opts.threads.writers
    );
    let fastq_input = is_fastq(&inputs[0].path);
    let outcome = if fastq_input {
        let dm = demuxer
            .as_ref()
            .context("raw FASTQ inputs are only demultiplexed: give --config")?;
        convert_fastq(&inputs, &output_dir, &opts, dm)?
    } else {
        convert(&inputs, &output_dir, &opts, demuxer.as_ref())?
    };
    let info = RunInfo {
        command: std::env::args().collect::<Vec<_>>().join(" "),
        lane_source,
        sensor_module: summary.sensor_module.clone(),
        summary_json: summary.path.clone(),
    };
    write_reports(&output_dir, &inputs, &outcome, &opts, &info).context("writing Reports/")?;
    if let Some(dm) = &demuxer {
        write_demux_reports(&output_dir, &outcome, dm, lane).context("writing Reports/")?;
    }

    let secs = t0.elapsed().as_secs_f64();
    let reads: u64 = outcome.inputs.iter().map(|s| s.reads).sum();
    let short: u64 = outcome.inputs.iter().map(|s| s.too_short).sum();
    for t in &outcome.targets {
        eprintln!("{}: {} reads, {} bases", t.file_name, t.reads, t.bases);
    }
    if let (Some(st), Some(dm)) = (&outcome.demux, &demuxer) {
        let total: u64 = st.reasons.iter().sum();
        let pct = |a: u64| 100.0 * a as f64 / total.max(1) as f64;
        for (s, x) in dm.design.samples.iter().zip(&st.samples) {
            eprintln!(
                "  {:<32} {:>12} reads {:6.2}%  full {:5.1}%",
                s.id,
                x.reads,
                pct(x.reads),
                100.0 * x.full as f64 / x.reads.max(1) as f64
            );
        }
        for (i, r) in rdb_convert::demux::REASONS.iter().enumerate().skip(1) {
            eprintln!(
                "  undetermined: {:<22} {:>12} {:6.2}%",
                r.name(),
                st.reasons[i],
                pct(st.reasons[i])
            );
        }
    }
    let written: u64 = outcome.inputs.iter().map(|s| s.written).sum();
    let short_what = match &demuxer {
        Some(dm) => format!(
            "too short (assigned: under {} bp after trimming; undetermined: under {} bp)",
            dm.design.min_trimmed_length, cli.min_length
        ),
        None => format!("shorter than {} bp", cli.min_length),
    };
    eprintln!(
        "{reads} reads read, {written} written, {short} {short_what}; {secs:.1} s ({:.0} reads/s)",
        reads as f64 / secs
    );
    Ok(())
}

/// Up to `n` reads from the start of the run, spread over its first files (one per device).
fn sample_reads(inputs: &[RdbInput], n: usize) -> Result<Vec<Vec<u8>>> {
    let files = inputs.len().clamp(1, 4);
    let quota = n.div_ceil(files);
    let mut reads = Vec::with_capacity(n);
    for input in inputs.iter().take(files) {
        if is_fastq(&input.path) {
            use std::io::BufRead;
            let f = std::fs::File::open(&input.path)?;
            let mut rd: Box<dyn BufRead> = if input.path.extension().is_some_and(|e| e == "gz") {
                Box::new(std::io::BufReader::new(flate2::read::MultiGzDecoder::new(
                    f,
                )))
            } else {
                Box::new(std::io::BufReader::new(f))
            };
            let mut line = String::new();
            let mut got = 0;
            for n in 0usize.. {
                line.clear();
                if got >= quota || rd.read_line(&mut line)? == 0 {
                    break;
                }
                if n % 4 == 1 {
                    reads.push(line.trim_end().to_ascii_uppercase().into_bytes());
                    got += 1;
                }
            }
            continue;
        }
        let mut r = RdbReader::open(&input.path)?;
        let mut got = 0;
        while got < quota {
            let Some(block) = r.next_block()? else { break };
            for i in 0..block.len().min(quota - got) {
                let mut seq = Vec::new();
                block.read(i)?.append_sequence(&mut seq);
                reads.push(seq);
                got += 1;
            }
        }
    }
    Ok(reads)
}

/// How often a random index window matches some sample, per structure and slot.
fn print_index_chance(dm: &Demuxer) {
    for (s, fx) in dm.design.structures.iter().zip(&dm.fast) {
        let part = |k: usize, name: &str| {
            fx.chance[k].map(|c| {
                format!(
                    "{name} {:.2}%{}",
                    100.0 * c,
                    if fx.dense[k] {
                        " (dense: one-index calls need it exact)"
                    } else {
                        ""
                    }
                )
            })
        };
        let parts: Vec<String> = [part(0, "i5"), part(1, "i7")]
            .into_iter()
            .flatten()
            .collect();
        if !parts.is_empty() {
            eprintln!(
                "{}: random index windows matching a sample: {} (limit {:.2}%)",
                s.name,
                parts.join(", "),
                100.0 * dm.design.max_index_chance
            );
        }
    }
}

fn print_design(d: &Design) {
    println!("config {}", d.source.display());
    for s in &d.structures {
        println!("structure {}: {}", s.name, s.template.text);
        if let Some(r) = &s.reverse {
            println!(
                "  read from the other end: {}  (written {:?})",
                r.text, s.reverse_reads
            );
        }
    }
    for (pi, p) in d.projects.iter().enumerate() {
        let o = |k: usize| {
            if !d
                .samples
                .iter()
                .any(|s| s.project == pi && s.index[k].is_some())
            {
                return "-".to_string();
            }
            let used = if d.unresolved && p.auto[k] {
                "undecided"
            } else {
                p.orientation[k].name()
            };
            if p.auto[k] {
                format!("auto -> {used}")
            } else {
                used.to_string()
            }
        };
        println!("project {}: i5 {}, i7 {}", p.name, o(0), o(1));
    }
    for s in &d.samples {
        let show = |k: usize| match (&s.sheet_index[k], &s.index[k]) {
            (Some(sheet), Some(read)) => {
                format!("{sheet} -> {}", String::from_utf8_lossy(read))
            }
            _ => "-".into(),
        };
        println!(
            "S{:<3} {:<12} {:<32} {:<12} i5 {:<24} i7 {:<24} {:?} mm={} partial={:?} trim={}",
            s.s_num,
            d.projects[s.project].name,
            s.id,
            d.structures[s.structure].name,
            show(0),
            show(1),
            s.index_required,
            s.mismatches,
            s.partial_reads,
            s.trim
        );
    }
}
