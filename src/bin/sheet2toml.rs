//! Draft a run TOML from a BCL Convert sample sheet, for review before running rdb-convert.
//!
//! sheet2toml SampleSheet.csv > run.toml

use anyhow::{Context, Result};
use clap::Parser;
use std::path::PathBuf;

/// Draft an rdb-convert run TOML from a BCL Convert sample sheet (v1 [Data] or v2
/// [BCLConvert_Data]). Review and edit it, then: rdb-convert --config run.toml --check RUN
#[derive(Parser)]
#[command(version, about)]
struct Cli {
    /// The sample sheet (CSV).
    sheet: PathBuf,
    /// Write here instead of standard output (refuses to overwrite).
    #[arg(short, long)]
    output: Option<PathBuf>,
}

fn main() -> Result<()> {
    let cli = Cli::parse();
    let text = std::fs::read_to_string(&cli.sheet)
        .with_context(|| format!("reading {}", cli.sheet.display()))?;
    let name = cli.sheet.file_name().map_or("sheet".into(), |n| n.to_string_lossy().into_owned());
    let toml = rdb_convert::sheet::sheet_to_toml(&text, &name)?;
    match cli.output {
        Some(p) => {
            anyhow::ensure!(!p.exists(), "{} exists", p.display());
            std::fs::write(&p, toml)?;
            eprintln!("wrote {}: review it, then rdb-convert --config {} --check", p.display(), p.display());
        }
        None => print!("{toml}"),
    }
    Ok(())
}
