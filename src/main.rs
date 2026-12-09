use anyhow::{Context, Result};
use clap::Parser;
use flate2::{Compression, write::GzEncoder};
use rdb_convert::rdb::{RdbReader, name_prefix};
use std::fs::File;
use std::io::{BufWriter, Write};
use std::path::{Path, PathBuf};

/// Convert Roche SBX RDB files to FASTQ.
///
/// Current mode writes one FASTQ per input RDB (a straight dump, for checking
/// against XOOS `raw_failed`). The bcl-convert-style layout and sample-sheet
/// demultiplexing are planned; see docs/design.md.
#[derive(Parser)]
#[command(version, about)]
struct Cli {
    /// Input .rdb files.
    #[arg(required = true)]
    inputs: Vec<PathBuf>,
    /// Output directory.
    #[arg(short, long)]
    output_dir: PathBuf,
    /// Only read the first N reads of each input (for quick tests).
    #[arg(long)]
    max_reads: Option<u64>,
    /// Drop reads shorter than this many bases (XOOS uses 50). 0 keeps every read.
    #[arg(long, default_value_t = 0)]
    min_length: usize,
    /// gzip level 1-9 (XOOS default is 1); 0 writes uncompressed .fastq.
    #[arg(long, default_value_t = 1, value_parser = clap::value_parser!(u32).range(0..=9))]
    gzip_level: u32,
}

fn main() -> Result<()> {
    let cli = Cli::parse();
    std::fs::create_dir_all(&cli.output_dir)?;
    let opts = Opts {
        max_reads: cli.max_reads,
        min_length: cli.min_length,
    };
    for input in &cli.inputs {
        let c = convert(input, &cli.output_dir, &opts, cli.gzip_level)
            .with_context(|| format!("converting {}", input.display()))?;
        eprintln!(
            "{}: {} reads read, {} written, {} shorter than {} bp dropped",
            input.display(),
            c.read,
            c.read - c.short,
            c.short,
            cli.min_length
        );
    }
    Ok(())
}

/// Output name `<device dir>_<file stem>.fastq[.gz]`, e.g. `device_3_PrimaryAnalysis_000001.fastq.gz`.
fn output_path(input: &Path, dir: &Path, gz: bool) -> PathBuf {
    let stem = input.file_stem().unwrap_or_default().to_string_lossy();
    let device = input
        .ancestors()
        .filter_map(|a| a.file_name())
        .map(|n| n.to_string_lossy())
        .find(|n| n.starts_with("device_"));
    let base = match device {
        Some(d) => format!("{d}_{stem}"),
        None => stem.into_owned(),
    };
    dir.join(format!("{base}.fastq{}", if gz { ".gz" } else { "" }))
}

struct Opts {
    max_reads: Option<u64>,
    min_length: usize,
}

#[derive(Default)]
struct Counts {
    read: u64,
    short: u64,
}

fn convert(input: &Path, dir: &Path, opts: &Opts, level: u32) -> Result<Counts> {
    let path = output_path(input, dir, level > 0);
    let file = BufWriter::with_capacity(1 << 20, File::create(&path)?);
    if level > 0 {
        let mut gz = GzEncoder::new(file, Compression::new(level));
        let n = write_fastq(input, &mut gz, opts)?;
        gz.finish()?.flush()?;
        Ok(n)
    } else {
        let mut f = file;
        let n = write_fastq(input, &mut f, opts)?;
        f.flush()?;
        Ok(n)
    }
}

fn write_fastq<W: Write>(input: &Path, out: &mut W, opts: &Opts) -> Result<Counts> {
    let mut reader = RdbReader::open(input)?;
    let (mut seq, mut qual) = (Vec::new(), Vec::new());
    let mut c = Counts::default();
    'blocks: while let Some(block) = reader.next_block()? {
        let prefix = name_prefix(&block.header);
        for i in 0..block.len() {
            if opts.max_reads.is_some_and(|m| c.read >= m) {
                break 'blocks;
            }
            c.read += 1;
            let r = block.read(i)?;
            if r.len < opts.min_length {
                c.short += 1;
                continue;
            }
            r.sequence(&mut seq);
            r.qualities(&mut qual);
            out.write_all(b"@")?;
            out.write_all(prefix.as_bytes())?;
            out.write_all(b":")?;
            out.write_all(&r.id())?;
            out.write_all(b"\n")?;
            out.write_all(&seq)?;
            out.write_all(b"\n+\n")?;
            out.write_all(&qual)?;
            out.write_all(b"\n")?;
        }
    }
    Ok(c)
}
