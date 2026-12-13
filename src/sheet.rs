//! BCL Convert sample sheet (v1 `[Data]` or v2 `[BCLConvert_Data]`) to a draft run TOML, for
//! people to review and edit before running rdb-convert.
//!
//! Choices made for the draft (each marked in the output):
//! - one project per `Sample_Project` (or `Project` when the sheet has none);
//! - structure from the indexes present and the adapter in the settings: `index` + `index2`
//!   -> `TruSeq_dual` (or `Nextera_dual` for a Nextera adapter; `TenX_3p` / `TenX_5p` when
//!   Read 1 is 28 / 26 cycles, 10x cell barcode + UMI), `index` only ->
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

struct Parsed {
    /// Project (safe name) -> samples; with the name as written in the sheet.
    projects: IndexMap<String, Vec<Row>>,
    sheet_names: IndexMap<String, String>,
    notes: Vec<String>,
    adapter: String,
    nextera: bool,
    /// Read 1 length from `[Reads]` (v2 `Read1Cycles`, or v1's first number).
    read1: Option<u32>,
}

fn parse_sheet(text: &str, source: &str) -> Result<Parsed> {
    let mut section = String::new();
    let mut settings: IndexMap<String, String> = IndexMap::new();
    let mut header: Option<Vec<String>> = None;
    let mut data_section = String::new();
    let mut rows: Vec<IndexMap<String, String>> = Vec::new();
    let mut read1: Option<u32> = None;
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
            "Reads" => {
                if c[0] == "Read1Cycles" {
                    read1 = c.get(1).and_then(|x| x.parse().ok());
                } else if let (None, Ok(n)) = (read1, c[0].parse()) {
                    read1 = Some(n);
                }
            }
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
        "{source}: no samples: expected a [BCLConvert_Data] or [Data] section with a header row"
    );
    let get = |r: &IndexMap<String, String>, k: &str| r.get(k).filter(|v| !v.is_empty()).cloned();

    // Projects and samples, rows for several lanes merged.
    let mut projects: IndexMap<String, Vec<Row>> = IndexMap::new();
    let mut notes: Vec<String> = Vec::new();
    let mut sheet_names: IndexMap<String, String> = IndexMap::new();
    for r in &rows {
        let Some(orig) = get(r, "Sample_ID") else {
            bail!("{source}: a {data_section} row has no Sample_ID")
        };
        let project = get(r, "Sample_Project").unwrap_or_else(|| "Project".into());
        let row = Row {
            id: safe_id(&orig),
            name: get(r, "Sample_Name").unwrap_or(orig.clone()),
            i7: get(r, "index").map(|s| s.to_ascii_uppercase()),
            i5: get(r, "index2").map(|s| s.to_ascii_uppercase()),
        };
        sheet_names.insert(safe_id(&project), project.clone());
        let list = projects.entry(safe_id(&project)).or_default();
        match list.iter().find(|x| x.id == row.id) {
            Some(x) if x.i7 == row.i7 && x.i5 == row.i5 => continue, // another lane
            Some(_) => bail!("{source}: Sample_ID {orig} appears with different indexes"),
            None => {}
        }
        if row.id != orig && row.name == orig {
            notes.push(format!("{source}: Sample_ID '{orig}' -> id '{}'", row.id));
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

    Ok(Parsed {
        projects,
        sheet_names,
        notes,
        adapter,
        nextera,
        read1,
    })
}

/// Choices given on the command line instead of guessed.
#[derive(Debug, Clone, Default)]
pub struct Options {
    /// Built-in structure for every project not in `per_project`.
    pub structure: Option<String>,
    /// (project as in the sheet, built-in structure).
    pub per_project: Vec<(String, String)>,
    pub input: Option<String>,
    pub output: Option<String>,
}

/// Convert sheet text to a draft TOML. `source` is named in the header comment.
pub fn sheet_to_toml(text: &str, source: &str) -> Result<String> {
    sheet_to_toml_with(text, source, &Options::default())
}

/// One sample sheet, with the built-in structure for all its projects (else `Options`, else
/// a guess).
#[derive(Debug, Clone)]
pub struct SheetInput<'a> {
    pub text: &'a str,
    pub source: &'a str,
    pub structure: Option<String>,
}

/// As [`sheet_to_toml`], with structures, input and output given.
pub fn sheet_to_toml_with(text: &str, source: &str, opts: &Options) -> Result<String> {
    sheets_to_toml(
        &[SheetInput {
            text,
            source,
            structure: None,
        }],
        opts,
    )
}

/// Several sheets (e.g. one per library type) into one run TOML. Project names must not
/// repeat across sheets. The result is checked to load as a run config.
pub fn sheets_to_toml(sheets: &[SheetInput], opts: &Options) -> Result<String> {
    let builtins = crate::template::builtin_structures();
    for name in opts
        .structure
        .iter()
        .chain(opts.per_project.iter().map(|x| &x.1))
        .chain(sheets.iter().filter_map(|s| s.structure.as_ref()))
    {
        ensure!(
            builtins.contains_key(name),
            "--structure {name}: not a built-in structure ({})",
            builtins.keys().cloned().collect::<Vec<_>>().join(", ")
        );
    }
    ensure!(!sheets.is_empty(), "no sample sheets");
    // Every project, with the sheet it came from.
    let mut parsed = Vec::new();
    for sh in sheets {
        parsed.push(parse_sheet(sh.text, sh.source)?);
    }
    let mut owner: IndexMap<String, usize> = IndexMap::new();
    for (i, ps) in parsed.iter().enumerate() {
        for p in ps.projects.keys() {
            if let Some(&j) = owner.get(p) {
                bail!(
                    "project {p} is in both {} and {}: give them different Sample_Project names \
                     (each project has one structure)",
                    sheets[j].source,
                    sheets[i].source
                );
            }
            owner.insert(p.clone(), i);
        }
    }
    let all_names = || {
        parsed
            .iter()
            .flat_map(|ps| ps.sheet_names.values().cloned())
            .collect::<Vec<_>>()
    };
    for (p, _) in &opts.per_project {
        ensure!(
            all_names().contains(p) || owner.contains_key(p),
            "--structure {p}=...: no project {p} in the sheets ({})",
            all_names().join(", ")
        );
    }
    let mut out = String::new();
    out.push_str(&format!(
        "# Run TOML from {} (sheet2toml). Check with:\n\
         #   rdb-convert --config THIS.toml --check\n\
         {{GUESS}}\n\
         # Index orientations are \"auto\" (decided from the reads at run time).\n",
        sheets
            .iter()
            .map(|s| s.source)
            .collect::<Vec<_>>()
            .join(", ")
    ));
    for n in parsed.iter().flat_map(|ps| &ps.notes) {
        out.push_str(&format!("# {n}\n"));
    }
    let path_line = |key: &str, v: &Option<String>, hint: &str| match v {
        Some(p) => format!("{key} = {}", q(p)),
        None => format!("# {key} = \"{hint}\""),
    };
    out.push_str(&format!(
        "\n[run]\n{}\n{}\nmin_trimmed_length = 50\npartial_reads = \"include\"\n",
        path_line("input", &opts.input, "/path/to/run_folder"),
        path_line("output", &opts.output, "/path/to/output"),
    ));

    let mut need_custom = false;
    let mut body = String::new();
    let mut guess_adapters: Vec<String> = Vec::new();
    for (pname, samples, si) in parsed
        .iter()
        .enumerate()
        .flat_map(|(i, ps)| ps.projects.iter().map(move |(n, v)| (n, v, i)))
    {
        let ps = &parsed[si];
        let (sheet_names, nextera) = (&ps.sheet_names, ps.nextera);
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
        let given = opts
            .per_project
            .iter()
            .find(|(p, _)| p == pname || sheet_names.get(pname) == Some(p))
            .map(|x| x.1.as_str())
            .or(sheets[si].structure.as_deref())
            .or(opts.structure.as_deref());
        let guessed = match (has7, has5) {
            (true, true) if nextera => "Nextera_dual",
            (true, true) if ps.read1 == Some(28) => "TenX_3p",
            (true, true) if ps.read1 == Some(26) => "TenX_5p",
            (true, true) => "TruSeq_dual",
            (true, false) => "TruSeq_single",
            (false, true) => {
                need_custom = true;
                "Custom_i5"
            }
            (false, false) => bail!("project {pname}: no indexes"),
        };
        if given.is_some() && guessed == "Custom_i5" {
            need_custom = false;
        }
        let (structure, note) = match given {
            Some(g) => (g, ""),
            None => {
                if !ps.adapter.is_empty() {
                    guess_adapters.push(ps.adapter.clone());
                }
                (
                    guessed,
                    match guessed {
                        "TenX_3p" => "   # guessed (Read 1 = 28 cycles): check; Flex: TenX_Flex",
                        "TenX_5p" => "   # guessed (Read 1 = 26 cycles): check",
                        _ => "   # guessed: check",
                    },
                )
            }
        };
        body.push_str(&format!(
            "\n[projects.{}]\nstructure = {}{note}\n",
            q(pname),
            q(structure)
        ));
        if mixed {
            body.push_str(
                "# WARNING: some samples lack an index the others have: split the project\n",
            );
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
        body.push_str(
            "index_mismatches = 1   # the most (2 allowed); samples with closer indexes get less\nsamples = [\n",
        );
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
         # Nextera_dual, TruSeq_smallRNA, TenX_3p, TenX_5p, TenX_Flex (10x: whole reads written,\n\
         # trim = false). Define your own under [structures.NAME] (see the README), or give a\n\
         # built-in name a [structures] entry to change e.g. strands.\n",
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
    let guess_note = if body.contains("   # guessed") {
        format!(
            "# Structures marked \"guessed\" come from the indexes present{}: check them,\n\
             # or give sheet2toml --structure.\n",
            if guess_adapters.is_empty() {
                String::new()
            } else {
                guess_adapters.dedup();
                format!(" and AdapterRead1 ({})", guess_adapters.join(", "))
            }
        )
    } else {
        String::new()
    };
    let out = out.replace("{GUESS}\n", &guess_note);
    crate::config::Design::parse(&out, std::path::Path::new("sheet2toml-output.toml"))
        .map_err(|e| anyhow::anyhow!("the drafted TOML does not load: {e:#}"))?;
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
    fn tenx_guessed_from_read1_cycles() {
        let v2 = V2.replace(
            "[BCLConvert_Settings]",
            "[Reads]\nRead1Cycles,28\nRead2Cycles,90\n\n[BCLConvert_Settings]",
        );
        let t = sheet_to_toml(&v2, "SampleSheet.csv").unwrap();
        assert!(t.contains("structure = \"TenX_3p\"   # guessed (Read 1 = 28 cycles)"));
        assert!(t.contains("structure = \"TruSeq_single\""));
        let v1 = V2.replace(
            "[BCLConvert_Settings]",
            "[Reads]\n26\n90\n\n[BCLConvert_Settings]",
        );
        let t = sheet_to_toml(&v1, "SampleSheet.csv").unwrap();
        assert!(t.contains("structure = \"TenX_5p\""));
    }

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
        assert_eq!(
            d.structures[1].template.slots(),
            vec![(crate::template::Slot::I7, 8)]
        );
    }

    #[test]
    fn structures_from_options() {
        let o = Options {
            structure: Some("TruSeq_dual".into()),
            per_project: vec![("Other".into(), "TruSeq_smallRNA".into())],
            input: Some("/runs/R3".into()),
            output: Some("/out/R3".into()),
        };
        let t = sheet_to_toml_with(V2, "s.csv", &o).unwrap();
        assert!(!t.contains("guessed"));
        assert!(t.contains("structure = \"TruSeq_smallRNA\""));
        assert!(t.contains("input = \"/runs/R3\""));
        // Dual structure for an i7-only project: refused, with the reason.
        let bad = Options {
            structure: Some("TruSeq_dual".into()),
            ..Default::default()
        };
        let e = sheet_to_toml_with(V2, "s.csv", &bad)
            .unwrap_err()
            .to_string();
        assert!(e.contains("does not load"), "{e}");
        let unknown = Options {
            structure: Some("Nope".into()),
            ..Default::default()
        };
        assert!(sheet_to_toml_with(V2, "s.csv", &unknown).is_err());
    }

    #[test]
    fn several_sheets_one_toml() {
        let small = "[BCLConvert_Data]\nSample_ID,index,Sample_Project\n\
                     m1,ACGTACGTAC,miRNA\nm2,TTGGCCAATT,miRNA\n";
        let nx = "[BCLConvert_Data]\nSample_ID,index,index2,Sample_Project\n\
                  d1,ACGTACGT,TTGGCCAA,DNA\n";
        let sheets = [
            SheetInput {
                text: V2,
                source: "a.csv",
                structure: None,
            },
            SheetInput {
                text: small,
                source: "b.csv",
                structure: Some("TruSeq_smallRNA".into()),
            },
            SheetInput {
                text: nx,
                source: "c.csv",
                structure: Some("Nextera_dual".into()),
            },
        ];
        let o = Options {
            structure: Some("TruSeq_dual".into()),
            per_project: vec![("Other".into(), "TruSeq_single".into())],
            ..Default::default()
        };
        let t = sheets_to_toml(&sheets, &o).unwrap();
        assert!(!t.contains("guessed"));
        let d = Design::parse(&t, Path::new("x.toml")).unwrap();
        let st = |p: &str| {
            let p = d.projects.iter().find(|x| x.name == p).unwrap();
            d.structures[p.structure].name.clone()
        };
        assert_eq!(st("ABLG01"), "TruSeq_dual");
        assert_eq!(st("Other"), "TruSeq_single");
        assert_eq!(st("miRNA"), "TruSeq_smallRNA");
        assert_eq!(st("DNA"), "Nextera_dual");
        // Same project in two sheets: refused.
        let dup = [
            sheets[0].clone(),
            SheetInput {
                source: "d.csv",
                ..sheets[0].clone()
            },
        ];
        assert!(sheets_to_toml(&dup, &o).is_err());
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
