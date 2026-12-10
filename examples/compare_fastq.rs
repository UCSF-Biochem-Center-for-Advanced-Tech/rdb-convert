//! Check that every read of a reference FASTQ (e.g. XOOS `raw_failed`) appears, identical and
//! in the same order, in our FASTQ, and count the reads we have that the reference does not.
//!
//! ```text
//! cargo run --release --example compare_fastq -- ours.fastq.gz reference.fastq.gz [label] [id-only]
//! ```
//!
//! Prints one tab-separated line:
//! label, ours, reference, identical, differing, missing, extra, extra_lt50, extra_ge50.
//! Names are compared up to the first whitespace (XOOS adds a trailing space). With `id-only`,
//! only the last two `:` fields (cycle and cell id) are compared, for runs where the
//! date/instrument/queue/run fields legitimately differ.
//! Exit status 1 if any reference read is missing or differs.

use flate2::read::MultiGzDecoder;
use std::fs::File;
use std::io::{BufRead, BufReader, Read};

struct Fastq {
    inner: Box<dyn BufRead>,
    lines: [Vec<u8>; 4],
    id_only: bool,
}

impl Fastq {
    fn open(path: &str, id_only: bool) -> std::io::Result<Self> {
        let f = File::open(path)?;
        let r: Box<dyn Read> = if path.ends_with(".gz") {
            Box::new(MultiGzDecoder::new(BufReader::with_capacity(1 << 20, f)))
        } else {
            Box::new(f)
        };
        Ok(Self {
            inner: Box::new(BufReader::with_capacity(1 << 20, r)),
            lines: Default::default(),
            id_only,
        })
    }

    /// Advance to the next record; false at end of file.
    fn next(&mut self) -> std::io::Result<bool> {
        for (i, line) in self.lines.iter_mut().enumerate() {
            line.clear();
            if self.inner.read_until(b'\n', line)? == 0 {
                if i == 0 {
                    return Ok(false);
                }
                return Err(std::io::Error::other("truncated FASTQ record"));
            }
            while line.last().is_some_and(|c| c.is_ascii_whitespace()) {
                line.pop();
            }
        }
        Ok(true)
    }

    fn name(&self) -> &[u8] {
        let n = &self.lines[0];
        let end = n
            .iter()
            .position(|c| c.is_ascii_whitespace())
            .unwrap_or(n.len());
        let name = &n[..end];
        if self.id_only {
            // Keep from the second-to-last ':' on.
            let mut colons = name.iter().rposition(|&c| c == b':');
            if let Some(i) = colons {
                colons = name[..i].iter().rposition(|&c| c == b':');
            }
            return colons.map_or(name, |i| &name[i + 1..]);
        }
        name
    }
}

fn main() -> std::io::Result<()> {
    let args: Vec<String> = std::env::args().collect();
    if args.len() < 3 {
        eprintln!("usage: compare_fastq OURS REFERENCE [LABEL]");
        std::process::exit(2);
    }
    let label = args.get(3).cloned().unwrap_or_else(|| args[1].clone());
    let id_only = args.get(4).is_some_and(|a| a == "id-only");
    let mut ours = Fastq::open(&args[1], id_only)?;
    let mut refr = Fastq::open(&args[2], id_only)?;
    let (mut n_ours, mut n_ref, mut same, mut differ, mut missing) = (0u64, 0u64, 0u64, 0u64, 0u64);
    let (mut extra_lt50, mut extra_ge50) = (0u64, 0u64);
    let mut count_extra = |len: usize| {
        if len < 50 {
            extra_lt50 += 1
        } else {
            extra_ge50 += 1
        }
    };

    'outer: while refr.next()? {
        n_ref += 1;
        loop {
            if !ours.next()? {
                missing += 1;
                // Count the rest of the reference as missing too.
                while refr.next()? {
                    n_ref += 1;
                    missing += 1;
                }
                break 'outer;
            }
            n_ours += 1;
            if ours.name() == refr.name() {
                if ours.lines[1] == refr.lines[1] && ours.lines[3] == refr.lines[3] {
                    same += 1;
                } else {
                    differ += 1;
                }
                break;
            }
            count_extra(ours.lines[1].len());
        }
    }
    while ours.next()? {
        n_ours += 1;
        count_extra(ours.lines[1].len());
    }
    let extra = extra_lt50 + extra_ge50;
    println!(
        "{label}\t{n_ours}\t{n_ref}\t{same}\t{differ}\t{missing}\t{extra}\t{extra_lt50}\t{extra_ge50}"
    );
    if missing > 0 || differ > 0 {
        std::process::exit(1);
    }
    Ok(())
}
