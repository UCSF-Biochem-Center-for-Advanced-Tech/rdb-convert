//! Finding a run's RDB files, its lane, and naming output files.

use anyhow::{Context, Result, bail, ensure};
use std::path::{Path, PathBuf};

/// One input RDB and where it sits in the run.
#[derive(Debug, Clone)]
pub struct RdbInput {
    pub path: PathBuf,
    /// From the `device_N` folder (0-based). Checked against each block header when read.
    pub device: u32,
    /// From `PrimaryAnalysis_NNNNNN.rdb` (1-based time chunk).
    pub chunk: u32,
}

fn device_of(path: &Path) -> Option<u32> {
    path.ancestors()
        .filter_map(|a| a.file_name()?.to_str())
        .find_map(|n| n.strip_prefix("device_")?.parse().ok())
}

fn chunk_of(path: &Path) -> Option<u32> {
    let name = path.file_name()?.to_str()?;
    let stem = name.split('.').next()?;
    stem.rsplit('_').next()?.parse().ok()
}

/// A raw FASTQ input (`.fastq`, `.fq`, optionally `.gz`) rather than an RDB.
pub fn is_fastq(path: &Path) -> bool {
    let n = path
        .file_name()
        .and_then(|n| n.to_str())
        .unwrap_or("")
        .to_ascii_lowercase();
    let n = n.strip_suffix(".gz").unwrap_or(&n);
    n.ends_with(".fastq") || n.ends_with(".fq")
}

impl RdbInput {
    pub fn from_path(path: PathBuf) -> Result<Self> {
        // Raw FASTQs may sit outside a device_N folder (device 0) and be named freely.
        let fastq = is_fastq(&path);
        let device = match device_of(&path) {
            Some(d) => d,
            None if fastq => 0,
            None => bail!("{}: not inside a device_N folder", path.display()),
        };
        let chunk = match chunk_of(&path) {
            Some(c) => c,
            None if fastq => 0,
            None => bail!("{}: name does not end in _NNNNNN.rdb", path.display()),
        };
        Ok(Self {
            path,
            device,
            chunk,
        })
    }
}

/// Expand the command-line inputs (one run folder, or RDB files) into RDB files in a fixed
/// order: by time chunk, then device. Returns the run folder too, when one can be found.
pub fn discover(inputs: &[PathBuf]) -> Result<(Vec<RdbInput>, Option<PathBuf>)> {
    let mut files = Vec::new();
    for input in inputs {
        if input.is_dir() {
            let capture = input.join("capture");
            let capture = if capture.is_dir() {
                capture
            } else {
                input.clone()
            };
            for dev in std::fs::read_dir(&capture)
                .with_context(|| format!("reading {}", capture.display()))?
            {
                let main = dev?.path().join("main");
                if !main.is_dir() {
                    continue;
                }
                for f in std::fs::read_dir(&main)? {
                    let p = f?.path();
                    let name = p.file_name().and_then(|n| n.to_str()).unwrap_or("");
                    if name.starts_with("PrimaryAnalysis_") && name.ends_with(".rdb") {
                        files.push(RdbInput::from_path(p)?);
                    }
                }
            }
            if files.is_empty() {
                // Raw FASTQs: PrimaryAnalysis_*.fastq[.gz] anywhere up to 3 levels down
                // (e.g. device_N/out/).
                collect_fastqs(input, 3, &mut files)?;
            }
        } else {
            files.push(RdbInput::from_path(input.clone())?);
        }
    }
    if files.is_empty() {
        bail!("no PrimaryAnalysis_*.rdb or PrimaryAnalysis_*.fastq[.gz] files found");
    }
    let n_fastq = files.iter().filter(|f| is_fastq(&f.path)).count();
    ensure!(
        n_fastq == 0 || n_fastq == files.len(),
        "inputs mix RDB and FASTQ files"
    );
    files.sort_by_key(|f| (f.chunk, f.device, f.path.clone()));
    files.dedup_by(|a, b| a.path == b.path);
    let run_dir = files[0]
        .path
        .ancestors()
        .find(|a| a.file_name().is_some_and(|n| n == "capture"))
        .and_then(|c| c.parent())
        .map(Path::to_path_buf);
    Ok((files, run_dir))
}

fn collect_fastqs(dir: &Path, depth: u32, out: &mut Vec<RdbInput>) -> Result<()> {
    for e in std::fs::read_dir(dir).with_context(|| format!("reading {}", dir.display()))? {
        let p = e?.path();
        if p.is_dir() {
            if depth > 0 {
                collect_fastqs(&p, depth - 1, out)?;
            }
        } else if is_fastq(&p)
            && p.file_name()
                .and_then(|n| n.to_str())
                .is_some_and(|n| n.starts_with("PrimaryAnalysis_"))
        {
            out.push(RdbInput::from_path(p)?);
        }
    }
    Ok(())
}

/// What the run's `*.summary.json` says about the sensor module.
#[derive(Debug, Clone, Default)]
pub struct RunSummary {
    pub path: Option<PathBuf>,
    pub lane: Option<u32>,
    pub sensor_module: Option<String>,
}

/// Read the lane from `<run>/*.summary.json`
/// (`Sensor Module` -> `Sensor Module Lane number used for the run queue`).
pub fn read_summary(run_dir: &Path) -> Result<RunSummary> {
    let mut found = None;
    for e in std::fs::read_dir(run_dir)? {
        let p = e?.path();
        if p.to_str().is_some_and(|s| s.ends_with(".summary.json")) {
            found = Some(p);
            break;
        }
    }
    let Some(path) = found else {
        return Ok(RunSummary::default());
    };
    let text = std::fs::read_to_string(&path)?;
    let json: serde_json::Value =
        serde_json::from_str(&text).with_context(|| format!("parsing {}", path.display()))?;
    let sm = &json["Sensor Module"];
    let lane = match &sm["Sensor Module Lane number used for the run queue"] {
        serde_json::Value::String(s) => s.trim().parse().ok(),
        serde_json::Value::Number(n) => n.as_u64().map(|n| n as u32),
        _ => None,
    };
    Ok(RunSummary {
        lane,
        sensor_module: sm["Sensor Module Name"].as_str().map(str::to_owned),
        path: Some(path),
    })
}

/// How output FASTQ files are named.
#[derive(Debug, Clone, Copy)]
pub struct Naming {
    /// `_R1_` (bcl-convert) instead of `_SBX_`.
    pub illumina: bool,
    pub gzip: bool,
}

impl Naming {
    /// `{sample}_S{n}_L{lane:03}[_D{device+1:02}]_SBX_001.fastq.gz`
    pub fn fastq(&self, sample: &str, s_num: usize, lane: u32, device: Option<u32>) -> String {
        let dev = device.map_or(String::new(), |d| format!("_D{:02}", d + 1));
        let read = if self.illumina { "R1" } else { "SBX" };
        let ext = if self.gzip { "fastq.gz" } else { "fastq" };
        format!("{sample}_S{s_num}_L{lane:03}{dev}_{read}_001.{ext}")
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn names() {
        let n = Naming {
            illumina: false,
            gzip: true,
        };
        assert_eq!(
            n.fastq("Undetermined", 0, 1, None),
            "Undetermined_S0_L001_SBX_001.fastq.gz"
        );
        assert_eq!(
            n.fastq("ABLG01_GEX", 3, 2, Some(0)),
            "ABLG01_GEX_S3_L002_D01_SBX_001.fastq.gz"
        );
        let i = Naming {
            illumina: true,
            gzip: false,
        };
        assert_eq!(i.fastq("X", 1, 1, None), "X_S1_L001_R1_001.fastq");
    }

    #[test]
    fn parses_input_paths() {
        let r = RdbInput::from_path("/r/capture/device_3/main/PrimaryAnalysis_000276.rdb".into())
            .unwrap();
        assert_eq!((r.device, r.chunk), (3, 276));
    }
}
