use anyhow::{Context, Result, bail};
use clap::Parser;
use std::path::PathBuf;
use std::time::Instant;

use rdb_convert::convert::{Layout, Options, RunInfo, convert, prepare_output, write_reports};
use rdb_convert::run::{Naming, discover, read_summary};

/// Convert a Roche SBX simplex run (RDB files) to FASTQ, bcl-convert style.
///
/// Without a sample sheet every read goes to `Undetermined_S0_L{lane}_SBX_001.fastq.gz`, as
/// bcl-convert does. Files are BGZF-compressed gzip and identical on every run. Sample-sheet
/// demultiplexing is planned (docs/design.md).
#[derive(Parser)]
#[command(version, about)]
struct Cli {
    /// A run folder (the one holding `capture/`), or individual PrimaryAnalysis_*.rdb files.
    #[arg(required = true)]
    inputs: Vec<PathBuf>,
    /// Output folder. Must be empty unless --force.
    #[arg(short, long)]
    output_dir: PathBuf,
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
    /// Worker threads (default: all cores).
    #[arg(short, long)]
    threads: Option<usize>,
}

fn main() -> Result<()> {
    let cli = Cli::parse();
    let t0 = Instant::now();
    if let Some(n) = cli.threads {
        rayon::ThreadPoolBuilder::new()
            .num_threads(n)
            .build_global()?;
    }

    let (inputs, run_dir) = discover(&cli.inputs)?;
    let summary = match &run_dir {
        Some(d) => read_summary(d)?,
        None => Default::default(),
    };
    let (lane, lane_source) = match (cli.lane, summary.lane) {
        (Some(l), _) => (l, "--lane".to_string()),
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
    };

    prepare_output(&cli.output_dir, cli.force)?;
    eprintln!(
        "{} RDB files, lane {lane} ({lane_source}), {} threads",
        inputs.len(),
        rayon::current_num_threads()
    );
    let outcome = convert(&inputs, &cli.output_dir, &opts)?;
    let info = RunInfo {
        command: std::env::args().collect::<Vec<_>>().join(" "),
        lane_source,
        sensor_module: summary.sensor_module.clone(),
        summary_json: summary.path.clone(),
    };
    write_reports(&cli.output_dir, &inputs, &outcome, &opts, &info).context("writing Reports/")?;

    let secs = t0.elapsed().as_secs_f64();
    let reads: u64 = outcome.inputs.iter().map(|s| s.reads).sum();
    let short: u64 = outcome.inputs.iter().map(|s| s.too_short).sum();
    for t in &outcome.targets {
        eprintln!("{}: {} reads, {} bases", t.file_name, t.reads, t.bases);
    }
    eprintln!(
        "{reads} reads read, {} written, {short} shorter than {} bp dropped; {secs:.1} s ({:.0} reads/s)",
        reads - short,
        cli.min_length,
        reads as f64 / secs
    );
    Ok(())
}
