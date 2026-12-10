//! Classify reads from a FASTQ (stdin, plain text) with a run config and summarise why
//! reads are not assigned: `zcat Undetermined*.fastq.gz | demux_debug run.toml [N]`.
//! With `DUMP=<reason>` (e.g. `no_structure`), the sequences of reads with that reason are
//! also written to stderr, one per line.
use std::collections::HashMap;
use std::io::BufRead;

use rdb_convert::config::Design;
use rdb_convert::demux::{Demuxer, Reason};

fn main() -> anyhow::Result<()> {
    let args: Vec<String> = std::env::args().collect();
    let dm = Demuxer::new(Design::load(args[1].as_ref())?);
    let max: usize = args.get(2).map_or(200_000, |s| s.parse().unwrap());
    let stdin = std::io::stdin();
    let mut lines = stdin.lock().lines();
    let mut tally: HashMap<(String, String), u64> = HashMap::new();
    let mut examples: HashMap<String, Vec<String>> = HashMap::new();
    let mut totals: HashMap<String, u64> = HashMap::new();
    let dump = std::env::var("DUMP").ok();
    let mut one_landmark = 0u64;
    let mut n = 0;
    while let (Some(_h), Some(seq), Some(_p), Some(_q)) =
        (lines.next(), lines.next(), lines.next(), lines.next())
    {
        let seq = seq?;
        n += 1;
        if n > max {
            break;
        }
        let c = dm.classify(seq.as_bytes());
        let st = c
            .structure
            .map_or("-".to_string(), |s| dm.design.structures[s].name.clone());
        let key = format!("{}/{}", c.reason.name(), st);
        let obs = |k: usize| {
            c.idx[k]
                .clone()
                .map_or("-".to_string(), |r| seq[r].to_string())
        };
        if c.reason == Reason::NoIndexMatch || c.reason == Reason::IndexConflict {
            *tally
                .entry((key.clone(), format!("i5={} i7={}", obs(0), obs(1))))
                .or_default() += 1;
        }
        if dump.as_deref() == Some(c.reason.name()) {
            eprintln!("{seq}");
        }
        *totals.entry(key.clone()).or_default() += 1;
        if c.one_landmark && c.reason == Reason::Assigned {
            one_landmark += 1;
        }
        let ex = examples.entry(key).or_default();
        if ex.len() < 6 {
            ex.push(format!(
                "{} lead={} | {}",
                obs(0),
                c.lead,
                &seq[..seq.len().min(110)]
            ));
        }
    }
    let mut keys: Vec<_> = examples.keys().cloned().collect();
    keys.sort();
    println!("== reads by reason/structure");
    for k in &keys {
        println!("{:10} {k}", totals[k]);
    }
    println!("{one_landmark:10} of the assigned placed from one 5' constant");
    for k in keys {
        println!("== {k}");
        for e in &examples[&k] {
            println!("   {e}");
        }
    }
    let mut t: Vec<_> = tally.into_iter().collect();
    t.sort_by_key(|x| std::cmp::Reverse(x.1));
    println!("== most common unmatched indexes");
    for ((k, i), c) in t.iter().take(30) {
        println!("{c:8} {k:32} {i}");
    }
    Ok(())
}
