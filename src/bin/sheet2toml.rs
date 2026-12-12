//! Build a run TOML from one or more BCL Convert sample sheets, each with its built-in
//! structure, for rdb-convert.
//!
//! sheet2toml rna.csv=TruSeq_dual mirna.csv=TruSeq_smallRNA --run-input RUN --run-output OUT -o run.toml

use anyhow::{Context, Result, ensure};
use clap::Parser;
use std::path::PathBuf;

/// Build an rdb-convert run TOML from BCL Convert sample sheets (v1 [Data] or v2
/// [BCLConvert_Data]). Give each sheet as SHEET=STRUCTURE to set the built-in structure of
/// all its projects (TruSeq_dual, TruSeq_single, Nextera_dual, TruSeq_smallRNA); sheets
/// without one get --structure, else a guess marked for review. With every structure and
/// --run-input/--run-output given, the TOML runs as written:
/// rdb-convert --config run.toml
#[derive(Parser)]
#[command(name = "sheet2toml", version = concat!(env!("CARGO_PKG_VERSION"), " (", env!("RDB_CONVERT_GIT_COMMIT"), ")"))]
struct Cli {
    /// Sample sheets: SHEET or SHEET=STRUCTURE. Projects must not repeat across sheets.
    #[arg(required = true)]
    sheets: Vec<String>,
    /// Write here instead of standard output (refuses to overwrite).
    #[arg(short, long)]
    output: Option<PathBuf>,
    /// Built-in structure: NAME for projects whose sheet names none, or PROJECT=NAME for one
    /// project (repeatable; overrides the sheet's).
    #[arg(short, long)]
    structure: Vec<String>,
    /// Run folder for [run] input.
    #[arg(long)]
    run_input: Option<String>,
    /// Output folder for [run] output.
    #[arg(long)]
    run_output: Option<String>,
}

fn main() -> Result<()> {
    let cli = Cli::parse();
    let mut opts = rdb_convert::sheet::Options {
        input: cli.run_input,
        output: cli.run_output,
        ..Default::default()
    };
    for s in &cli.structure {
        match s.split_once('=') {
            Some((p, n)) => opts.per_project.push((p.to_string(), n.to_string())),
            None => {
                ensure!(opts.structure.is_none(), "--structure NAME given twice");
                opts.structure = Some(s.clone());
            }
        }
    }
    // SHEET=STRUCTURE: split at the last '=' unless the whole argument is an existing file.
    let mut loaded = Vec::new();
    for arg in &cli.sheets {
        let (path, structure) = match arg.rsplit_once('=') {
            Some((p, n)) if !std::path::Path::new(arg).exists() => (p, Some(n.to_string())),
            _ => (arg.as_str(), None),
        };
        let text =
            std::fs::read_to_string(path).with_context(|| format!("reading sheet {path}"))?;
        let name = std::path::Path::new(path)
            .file_name()
            .map_or(path.to_string(), |n| n.to_string_lossy().into_owned());
        loaded.push((text, name, structure));
    }
    let inputs: Vec<rdb_convert::sheet::SheetInput> = loaded
        .iter()
        .map(|(text, name, structure)| rdb_convert::sheet::SheetInput {
            text,
            source: name,
            structure: structure.clone(),
        })
        .collect();
    let toml = rdb_convert::sheet::sheets_to_toml(&inputs, &opts)?;
    let ready = !toml.contains("# guessed: check") && opts.input.is_some() && opts.output.is_some();
    match cli.output {
        Some(p) => {
            ensure!(!p.exists(), "{} exists", p.display());
            std::fs::write(&p, toml)?;
            if ready {
                eprintln!(
                    "wrote {}: rdb-convert --config {}",
                    p.display(),
                    p.display()
                );
            } else {
                eprintln!(
                    "wrote {}: fill in what is marked (guessed structures, run input/output), \
                     then rdb-convert --config {} --check",
                    p.display(),
                    p.display()
                );
            }
        }
        None => print!("{toml}"),
    }
    Ok(())
}
