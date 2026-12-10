//! BCL Convert sample sheet (v1 `[Data]` or v2 `[BCLConvert_Data]`) to a draft run TOML, for
//! people to review and edit before running rdb-convert.
//!
//! Choices made for the draft (each marked in the output):
//! - one project per `Sample_Project` (or `Project` when the sheet has none);
//! - structure from the indexes present and the adapter in the settings: `index` + `index2`
//!   -> `TruSeq_dual` (or `Nextera_dual` for a Nextera adapter), `index` only ->
//!   `TruSeq_single`, `index2` only -> an i5-only structure to fill in;
//! - index orientations `auto` (decided from the reads at run time; sheets differ in how they
//!   write i5);
//! - Sample_IDs made safe for file names, the original kept as `name`; repeated rows (one per
//!   lane) merged.

use anyhow::{Result, bail, ensure};
use indexmap::IndexMap;

#[derive(Debug, Clone)]
struct Row {
    id: String,
    name: String,
    i7: Option<String>,
    i5: Option<String>,
}

fn cells(line: &str) -> Vec<String> {
    line.split(',')
        .map(|c| c.trim().trim_matches('"').trim().to_string())
        .collect()
}

fn safe_id(s: &str) -> String {
    let mut out: String = s
        .chars()
        .map(|c| {
            if c.is_ascii_alphanumeric() || c == '_' || c == '-' || c == '.' {
                c
            } else {
                '_'
            }
        })
        .collect();
    while out.starts_with('.') {
        out.remove(0);
    }
    if out.is_empty() { "sample".into() } else { out }
}

fn q(s: &str) -> String {
    toml::Value::String(s.to_string()).to_string()
}

/// Convert sheet text to a draft TOML. `source` is named in the header comment.
pub fn sheet_to_toml(text: &str, source: &str) -> Result<String> {
    let mut section = String::new();
    let mut settings: IndexMap<String, String> = IndexMap::new();
    let mut header: Option<Vec<String>> = None;
    let mut data_section = String::new();
    let mut rows: Vec<IndexMap<String, String>> = Vec::new();
    for raw in text.lines() {
        let line = raw.trim_start_matches('\u{feff}').trim();
        if line.trim_matches(',').is_empty() {
            continue;
        }
        if line.starts_with('[') {
            section = line
                .trim_matches(',')
                .trim_matches(|c| c == '[' || c == ']')
                .to_string();
            header = None;
            continue;
        }
        let c = cells(line);
        match section.as_str() {
            "Settings" | "BCLConvert_Settings" if c.len() >= 2 => {
                settings.insert(c[0].clone(), c[1].clone());
            }
            "Data" | "BCLConvert_Data" => match &header {
                None => {
                    header = Some(c);
                    data_section = section.clone();
                }
                Some(h) => {
                    rows.push(h.iter().cloned().zip(c).collect());
                }
            },
            _ => {}
        }
    }
    ensure!(
        !rows.is_empty(),
        "no samples: expected a [BCLConvert_Data] or [Data] section with a header row"
    );
    let get = |r: &IndexMap<String, String>, k: &str| {
        r.get(k).filter(|v| !v.is_empty()).cloned()
    };

    // Projects and samples, rows for several lanes merged.
    let mut projects: IndexMap<String, Vec<Row>> = IndexMap::new();
    let mut notes: Vec<String> = Vec::new();
    for r in &rows {
        let Some(orig) = get(r, "Sample_ID") else {
            bail!("a {data_section} row has no Sample_ID")
        };
        let project = get(r, "Sample_Project").unwrap_or_else(|| "Project".into());
        let row = Row {
            id: safe_id(&orig),
            name: get(r, "Sample_Name").unwrap_or(orig.clone()),
            i7: get(r, "index").map(|s| s.to_ascii_uppercase()),
            i5: get(r, "index2").map(|s| s.to_ascii_uppercase()),
        };
        let list = projects.entry(safe_id(&project)).or_default();
        match list.iter().find(|x| x.id == row.id) {
            Some(x) if x.i7 == row.i7 && x.i5 == row.i5 => continue, // another lane
            Some(_) => bail!("Sample_ID {orig} appears with different indexes"),
            None => {}
        }
        if row.id != orig && row.name == orig {
            notes.push(format!("Sample_ID '{orig}' -> id '{}'", row.id));
        }
        list.push(row);
    }

    let adapter = settings
        .get("AdapterRead1")
        .or(settings.get("Adapter"))
        .cloned()
        .unwrap_or_default()
        .to_ascii_uppercase();
    let nextera = adapter.starts_with("CTGTCTCTTATACACATCT");

    let mut out = String::new();
    out.push_str(&format!(
        "# Draft run TOML from {source} (sheet2toml). Review before running:\n\
         #   rdb-convert --config THIS.toml --check RUN_FOLDER\n\
         # Check each project's structure: it was guessed from the indexes present{}.\n\
         # Index orientations are \"auto\" (decided from the reads); set as_written / revcomp\n\
         # once known.\n",
        if adapter.is_empty() {
            String::new()
        } else {
            format!(" and AdapterRead1 {adapter}")
        }
    ));
    for n in &notes {
        out.push_str(&format!("# {n}\n"));
    }
    out.push_str(
        "\n[run]\n\
         # input = \"/path/to/run_folder\"\n\
         # output = \"/path/to/output\"\n\
         min_trimmed_length = 50\n\
         partial_reads = \"include\"\n",
    );

    let mut need_custom = false;
    let mut body = String::new();
    for (pname, samples) in &projects {
        let has7 = samples.iter().any(|s| s.i7.is_some());
        let has5 = samples.iter().any(|s| s.i5.is_some());
        let mixed = samples
            .iter()
            .any(|s| s.i7.is_some() != has7 || s.i5.is_some() != has5);
        let lens = |f: &dyn Fn(&Row) -> Option<usize>| {
            let mut v: Vec<usize> = samples.iter().filter_map(f).collect();
            v.sort();
            v.dedup();
            v
        };
        let l7 = lens(&|s: &Row| s.i7.as_ref().map(|x| x.len()));
        let l5 = lens(&|s: &Row| s.i5.as_ref().map(|x| x.len()));
        let structure = match (has7, has5) {
            (true, true) if nextera => "Nextera_dual",
            (true, true) => "TruSeq_dual",
            (true, false) => "TruSeq_single",
            (false, true) => {
                need_custom = true;
                "Custom_i5"
            }
            (false, false) => bail!("project {pname}: no indexes"),
        };
        body.push_str(&format!("\n[projects.{}]\nstructure = {}   # guessed: check\n", q(pname), q(structure)));
        if mixed {
            body.push_str("# WARNING: some samples lack an index the others have: split the project\n");
        }
        if l7.len() > 1 || l5.len() > 1 {
            body.push_str(&format!(
                "# WARNING: index lengths differ (i7 {l7:?}, i5 {l5:?}): split the project by length\n"
            ));
        }
        if has5 {
            body.push_str("i5_orientation = \"auto\"\n");
        }
        if has7 {
            body.push_str("i7_orientation = \"auto\"\n");
        }
        body.push_str("index_mismatches = 1\nsamples = [\n");
        for s in samples {
            let mut parts = vec![format!("id = {}", q(&s.id))];
            if s.name != s.id {
                parts.push(format!("name = {}", q(&s.name)));
            }
            if let Some(x) = &s.i5 {
                parts.push(format!("i5 = {}", q(x)));
            }
            if let Some(x) = &s.i7 {
                parts.push(format!("i7 = {}", q(x)));
            }
            body.push_str(&format!("  {{ {} }},\n", parts.join(", ")));
        }
        body.push_str("]\n");
    }
    out.push_str(
        "\n# Built-in structures (no [structures] entry needed): TruSeq_dual, TruSeq_single,\n\
         # Nextera_dual, TruSeq_smallRNA. Define your own under [structures.NAME] (see the\n\
         # README), or give a built-in name a [structures] entry to change e.g. strands.\n",
    );
    if need_custom {
        out.push_str(
            "\n[structures.Custom_i5]   # i5 only: fill in the constant after the index\n\
             template = \"[lead:0-10] {P5} [i5:*] {READ1_PRIMER} [ins]\"\n\n\
             [constants]\n\
             READ1_PRIMER = \"ACGT\"   # replace\n",
        );
    }
    out.push_str(&body);
    Ok(out)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::config::Design;
    use std::path::Path;

    const V2: &str = "[Header]\nFileFormatVersion,2\n\n[BCLConvert_Settings]\n\
        AdapterRead1,AGATCGGAAGAGCACACGTCTGAACTCCAGTCA\n\n[BCLConvert_Data]\n\
        Lane,Sample_ID,index,index2,Sample_Project\n\
        1,GEX 1,GTCACGGGTG,AACGATAACA,ABLG01\n\
        2,GEX 1,GTCACGGGTG,AACGATAACA,ABLG01\n\
        1,GDO,CACCGCACCA,ATTGACAGTC,ABLG01\n\
        1,lib_a,ACGTACGT,,Other\n\
        1,lib_b,TTGGCCAA,,Other\n";

    #[test]
    fn v2_sheet_round_trips() {
        let t = sheet_to_toml(V2, "SampleSheet.csv").unwrap();
        assert!(t.contains("structure = \"TruSeq_dual\""));
        assert!(t.contains("structure = \"TruSeq_single\""));
        assert!(t.contains("id = \"GEX_1\", name = \"GEX 1\""));
        assert_eq!(t.matches("GEX_1").count(), 2); // note + one sample (lanes merged)
        let d = Design::parse(&t, Path::new("draft.toml")).unwrap();
        assert!(d.unresolved);
        assert_eq!(d.samples.len(), 4);
        assert_eq!(d.structures.len(), 2);
        assert_eq!(d.structures[1].template.slots(), vec![(crate::template::Slot::I7, 8)]);
    }

    #[test]
    fn v1_nextera_sheet() {
        let s = "[Settings]\nAdapter,CTGTCTCTTATACACATCT\n[Data]\n\
                 Sample_ID,Sample_Name,index,index2\nA,,ACGTACGT,TTGGCCAA\nB,,GGTTAACC,CCAATTGG\n";
        let t = sheet_to_toml(s, "x.csv").unwrap();
        assert!(t.contains("[projects.\"Project\"]"));
        assert!(t.contains("structure = \"Nextera_dual\""));
        Design::parse(&t, Path::new("draft.toml")).unwrap();
    }
}
