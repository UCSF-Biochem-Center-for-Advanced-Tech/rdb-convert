//! The run TOML: run settings, constants, read structures, projects and samples.
//! See docs/examples/*.rdb-convert.toml. Everything is checked before any RDB is read.

use anyhow::{Context, Result, bail, ensure};
use indexmap::IndexMap;
use serde::Deserialize;
use std::path::{Path, PathBuf};

use crate::align::Pattern;
use crate::align::{edit_distance, revcomp};
use crate::template::{
    Element, ErrorRates, Slot, Template, builtin_constants, builtin_structures, builtin_trim,
};

#[derive(Debug, Clone, Copy, PartialEq, Eq, Deserialize, Default)]
#[serde(rename_all = "snake_case")]
pub enum PartialReads {
    /// Write partial reads with the full ones.
    #[default]
    Include,
    /// Count them, do not write them.
    Exclude,
    /// Write them to `<Project>/partial/`.
    Separate,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq, Deserialize, Default)]
#[serde(rename_all = "snake_case")]
pub enum Orientation {
    #[default]
    AsWritten,
    Revcomp,
    Auto,
}

/// Which ends of the molecule reads start from.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Deserialize, Default)]
#[serde(rename_all = "snake_case")]
pub enum Strands {
    /// Reads start at the template's first element.
    #[default]
    Forward,
    /// Either end: the reversed template is matched too.
    Both,
}

/// What to write for reads that matched the reversed template.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Deserialize, Default)]
#[serde(rename_all = "snake_case")]
pub enum ReverseReads {
    /// Reverse-complement them, so every read of a sample is on the template's strand.
    #[default]
    Revcomp,
    /// Write them as sequenced.
    AsRead,
}

impl Orientation {
    pub fn name(self) -> &'static str {
        match self {
            Orientation::AsWritten => "as_written",
            Orientation::Revcomp => "revcomp",
            Orientation::Auto => "auto",
        }
    }
}

#[derive(Debug, Clone, Copy, PartialEq, Eq, Deserialize, Default)]
#[serde(rename_all = "snake_case")]
pub enum IndexRequired {
    /// Every index the sample has must be read and match.
    #[serde(alias = "both")]
    All,
    /// One index that identifies the sample on its own is enough (or all of them, if none
    /// does alone); an index read that matches no sample is ignored, one that matches another
    /// sample makes it a conflict.
    #[default]
    Unique,
    /// As `unique`, but every index that was read must match (0.3 behaviour).
    UniqueStrict,
    /// Only i5 is used.
    I5,
    /// Only i7 is used.
    I7,
}

#[derive(Debug, Deserialize)]
#[serde(deny_unknown_fields)]
struct File {
    run: RunSection,
    #[serde(default)]
    constants: IndexMap<String, String>,
    #[serde(default)]
    structures: IndexMap<String, StructureSection>,
    projects: IndexMap<String, ProjectSection>,
}

#[derive(Debug, Deserialize)]
#[serde(deny_unknown_fields)]
struct RunSection {
    input: Option<PathBuf>,
    output: Option<PathBuf>,
    lane: Option<u32>,
    #[serde(default)]
    min_trimmed_length: usize,
    /// Default for every project; a structure's or project's own `trim` wins.
    trim: Option<bool>,
    #[serde(default)]
    partial_reads: PartialReads,
    #[serde(default = "six")]
    min_adapter_overlap: usize,
    /// Index slots where more than this share of random windows lie within some sample's
    /// allowance are "dense": a call resting on one index there needs it exact.
    #[serde(default = "chance_default")]
    max_index_chance: f64,
    /// Reads with no 5' side (starting inside the insert): assign them by an index after the
    /// 3' adapter. Default for every structure; a structure's own `rescue_3p` wins.
    #[serde(default = "yes")]
    rescue_3p: bool,
}

fn yes() -> bool {
    true
}

fn chance_default() -> f64 {
    DEFAULT_MAX_INDEX_CHANCE
}

/// Default for `[run] max_index_chance`.
pub const DEFAULT_MAX_INDEX_CHANCE: f64 = 0.05;

fn six() -> usize {
    6
}
/// Largest `index_mismatches` a config may set. At 2, a damaged or junk index window
/// within 2 edits of a lone, distinct barcode gets assigned to it (measured with absent
/// barcodes: 45-106 junk reads per barcode per 2M reads at 2, 1-2 at 1), so 2 is opt-in.
pub const MAX_INDEX_MISMATCHES: u32 = 2;
/// Default `index_mismatches`: each sample gets the most its sheet allows, up to 1.
pub const DEFAULT_INDEX_MISMATCHES: u32 = 1;

fn default_mismatches() -> u32 {
    DEFAULT_INDEX_MISMATCHES
}

#[derive(Debug, Deserialize)]
#[serde(deny_unknown_fields)]
struct StructureSection {
    /// May be left out for a built-in name (to change its other settings).
    template: Option<String>,
    min_adapter_overlap: Option<usize>,
    /// Default edits allowed in 5' / 3' constants, as a fraction of their length.
    error_rate_5p: Option<f64>,
    error_rate_3p: Option<f64>,
    #[serde(default)]
    strands: Strands,
    #[serde(default)]
    reverse_reads: ReverseReads,
    /// Trim reads of this structure (overrides `[run] trim` and the built-in default).
    trim: Option<bool>,
    /// Assign reads without a 5' side by the index after the 3' adapter (overrides `[run]`).
    rescue_3p: Option<bool>,
}

#[derive(Debug, Deserialize)]
#[serde(deny_unknown_fields)]
struct ProjectSection {
    structure: String,
    /// Trim this project's reads (overrides the structure's and the run's `trim`).
    trim: Option<bool>,
    #[serde(default)]
    i5_orientation: Orientation,
    #[serde(default)]
    i7_orientation: Orientation,
    /// Most edits allowed per index; each sample gets less where another sample's indexes are
    /// closer (floor((d - 1) / 2)). Default 1, at most 2 (set explicitly).
    #[serde(default = "default_mismatches")]
    index_mismatches: u32,
    #[serde(default)]
    index_required: IndexRequired,
    partial_reads: Option<PartialReads>,
    samples: Vec<SampleEntry>,
}

#[derive(Debug, Deserialize)]
#[serde(deny_unknown_fields)]
struct SampleEntry {
    id: String,
    name: Option<String>,
    i5: Option<String>,
    i7: Option<String>,
    adapter_3p: Option<String>,
}

#[derive(Debug, Clone)]
pub struct Structure {
    pub name: String,
    pub template: Template,
    /// The template read from the other end, with `strands = "both"`.
    pub reverse: Option<Template>,
    pub reverse_reads: ReverseReads,
    pub min_adapter_overlap: usize,
    /// `trim` set for the structure, or its built-in default (10x structures: false).
    pub trim: Option<bool>,
    /// Assign reads without a 5' side by an index after the 3' adapter.
    pub rescue_3p: bool,
    /// Samples (indexes into `Design::samples`) using this structure.
    pub samples: Vec<usize>,
}

#[derive(Debug, Clone)]
pub struct Project {
    pub name: String,
    pub structure: usize,
    pub index_required: IndexRequired,
    pub mismatches: u32,
    pub partial_reads: PartialReads,
    /// Write the insert only (true) or the whole read (false).
    pub trim: bool,
    /// [i5, i7] as used (auto resolved, or as_written while unresolved).
    pub orientation: [Orientation; 2],
    /// Was the orientation set to auto in the TOML?
    pub auto: [bool; 2],
}

#[derive(Debug, Clone)]
pub struct Sample {
    pub id: String,
    pub name: String,
    pub project: usize,
    pub structure: usize,
    /// bcl-convert sample number (S1, S2, ... in file order).
    pub s_num: usize,
    /// Index as it appears in reads (after orientation), per slot: [i5, i7].
    pub index: [Option<Vec<u8>>; 2],
    /// The same, prepared for searching.
    pub index_pattern: [Option<Pattern>; 2],
    /// Reverse complements, for reads matching the reversed template.
    pub index_pattern_rc: [Option<Pattern>; 2],
    /// Index as written in the TOML.
    pub sheet_index: [Option<String>; 2],
    /// May this slot alone identify the sample (no other sample of the structure is within
    /// both samples' mismatch allowance on it)?
    pub alone_on: [bool; 2],
    pub adapter_3p: Option<String>,
    pub mismatches: u32,
    pub index_required: IndexRequired,
    pub partial_reads: PartialReads,
    /// Write the insert only (true) or the whole read (false); the project's setting.
    pub trim: bool,
}

pub fn slot_ix(s: Slot) -> usize {
    match s {
        Slot::I5 => 0,
        Slot::I7 => 1,
    }
}

#[derive(Debug, Clone)]
pub struct Design {
    pub source: PathBuf,
    pub text: String,
    pub input: Option<PathBuf>,
    pub output: Option<PathBuf>,
    pub lane: Option<u32>,
    pub min_trimmed_length: usize,
    pub max_index_chance: f64,
    pub constants: IndexMap<String, String>,
    pub structures: Vec<Structure>,
    pub projects: Vec<Project>,
    pub samples: Vec<Sample>,
    /// Some orientation is still auto: indexes of those slots are placeholders (as written)
    /// until [`Design::resolve_orientation`].
    pub unresolved: bool,
    /// Adjustments made while loading (e.g. index mismatches lowered), to report.
    pub notes: Vec<String>,
}

fn safe_name(s: &str) -> bool {
    !s.is_empty()
        && s.bytes()
            .all(|b| b.is_ascii_alphanumeric() || b == b'_' || b == b'-' || b == b'.')
        && !s.starts_with('.')
}

fn dna(s: &str, what: &str) -> Result<Vec<u8>> {
    let u = s.trim().to_ascii_uppercase();
    ensure!(
        !u.is_empty() && u.bytes().all(|b| b"ACGT".contains(&b)),
        "{what}: '{s}' is not an A/C/G/T sequence"
    );
    Ok(u.into_bytes())
}

impl Design {
    pub fn load(path: &Path) -> Result<Design> {
        let text =
            std::fs::read_to_string(path).with_context(|| format!("reading {}", path.display()))?;
        Self::parse(&text, path).with_context(|| format!("in {}", path.display()))
    }

    pub fn parse(text: &str, path: &Path) -> Result<Design> {
        Self::parse_with(text, path, &[])
    }

    /// The design with auto orientations replaced by `choices` (project index, slot, choice).
    pub fn resolve_orientation(&self, choices: &[(usize, Slot, Orientation)]) -> Result<Design> {
        let named: Vec<(String, Slot, Orientation)> = choices
            .iter()
            .map(|&(p, s, o)| (self.projects[p].name.clone(), s, o))
            .collect();
        let d = Self::parse_with(&self.text, &self.source, &named)?;
        ensure!(!d.unresolved, "some auto orientation was not resolved");
        Ok(d)
    }

    /// (project, slot) pairs whose orientation is auto and not yet resolved.
    pub fn auto_slots(&self) -> Vec<(usize, Slot)> {
        if !self.unresolved {
            return Vec::new();
        }
        let mut v = Vec::new();
        for (i, p) in self.projects.iter().enumerate() {
            for (k, slot) in [(0, Slot::I5), (1, Slot::I7)] {
                if p.auto[k]
                    && self
                        .samples
                        .iter()
                        .any(|s| s.project == i && s.index[k].is_some())
                {
                    v.push((i, slot));
                }
            }
        }
        v
    }

    fn parse_with(
        text: &str,
        path: &Path,
        chosen: &[(String, Slot, Orientation)],
    ) -> Result<Design> {
        let f: File = toml::from_str(text)?;
        let mut unresolved = false;
        let mut constants = builtin_constants();
        for (k, v) in &f.constants {
            ensure!(
                safe_name(k),
                "constant name '{k}': use letters, digits, _ - ."
            );
            let seq = dna(v, &format!("constant {k}"))?;
            constants.insert(k.clone(), String::from_utf8(seq).unwrap());
        }

        // Structures, in the order projects first use them. Built-in names need no
        // [structures] entry; `*` index lengths come from the project's samples, so one name
        // can yield several structures (named with their lengths if they differ).
        let builtins = builtin_structures();
        let mut structures: Vec<Structure> = Vec::new();
        let mut by_text: IndexMap<(String, String), usize> = IndexMap::new();
        let mut proj_struct: IndexMap<String, usize> = IndexMap::new();
        let default_section = StructureSection {
            template: None,
            min_adapter_overlap: None,
            error_rate_5p: None,
            error_rate_3p: None,
            strands: Strands::default(),
            reverse_reads: ReverseReads::default(),
            trim: None,
            rescue_3p: None,
        };
        for (pname, p) in &f.projects {
            let s = match f.structures.get(&p.structure) {
                Some(s) => s,
                None if builtins.contains_key(&p.structure) => &default_section,
                None => bail!(
                    "project {pname}: structure '{}' is neither in [structures] (defined: {}) \
                     nor built in ({})",
                    p.structure,
                    f.structures.keys().cloned().collect::<Vec<_>>().join(", "),
                    builtins.keys().cloned().collect::<Vec<_>>().join(", ")
                ),
            };
            let mut text = match (&s.template, builtins.get(&p.structure)) {
                (Some(t), _) => t.clone(),
                (None, Some(t)) => t.clone(),
                (None, None) => bail!("structure {}: no template", p.structure),
            };
            let mut lens = String::new();
            for (slot, pick) in [("i5", 0usize), ("i7", 1)] {
                let star = format!("[{slot}:*]");
                if !text.contains(&star) {
                    continue;
                }
                let mut seen: Vec<usize> = p
                    .samples
                    .iter()
                    .filter_map(|e| {
                        if pick == 0 {
                            e.i5.as_ref()
                        } else {
                            e.i7.as_ref()
                        }
                    })
                    .map(|x| x.trim().len())
                    .collect();
                seen.sort();
                seen.dedup();
                let n = match seen[..] {
                    [n] => n,
                    [] => bail!(
                        "project {pname}: structure {} reads an {slot}, but no sample has one",
                        p.structure
                    ),
                    _ => bail!(
                        "project {pname}: {slot} lengths differ ({:?}); put each length in its \
                         own project",
                        seen
                    ),
                };
                text = text.replace(&star, &format!("[{slot}:{n}]"));
                lens.push_str(&format!("_{slot}x{n}"));
            }
            if let Some(&i) = by_text.get(&(p.structure.clone(), text.clone())) {
                proj_struct.insert(pname.clone(), i);
                continue;
            }
            let def = ErrorRates::default();
            let rates = ErrorRates {
                five: s.error_rate_5p.unwrap_or(def.five),
                three: s.error_rate_3p.unwrap_or(def.three),
            };
            ensure!(
                (0.0..=0.35).contains(&rates.five) && (0.0..=0.35).contains(&rates.three),
                "structure {}: error rates must be 0-0.35",
                p.structure
            );
            let template = Template::parse(&text, &constants, rates)
                .with_context(|| format!("structure {}", p.structure))?;
            let reverse = match s.strands {
                Strands::Forward => None,
                Strands::Both => Some(
                    template
                        .reversed()
                        .with_context(|| format!("structure {}", p.structure))?,
                ),
            };
            let name = if structures.iter().any(|x| x.name == p.structure) {
                format!("{}{lens}", p.structure)
            } else {
                p.structure.clone()
            };
            by_text.insert((p.structure.clone(), text), structures.len());
            proj_struct.insert(pname.clone(), structures.len());
            structures.push(Structure {
                name,
                template,
                reverse,
                reverse_reads: s.reverse_reads,
                min_adapter_overlap: s.min_adapter_overlap.unwrap_or(f.run.min_adapter_overlap),
                trim: s.trim.or(if s.template.is_none() {
                    builtin_trim(&p.structure)
                } else {
                    None
                }),
                rescue_3p: s.rescue_3p.unwrap_or(f.run.rescue_3p),
                samples: Vec::new(),
            });
        }

        let mut projects = Vec::new();
        let mut samples: Vec<Sample> = Vec::new();
        for (pname, p) in &f.projects {
            ensure!(
                safe_name(pname),
                "project name '{pname}': use letters, digits, _ - . (it names a folder)"
            );
            ensure!(!p.samples.is_empty(), "project {pname} has no samples");
            ensure!(
                p.index_mismatches <= MAX_INDEX_MISMATCHES,
                "project {pname}: index_mismatches 0-{MAX_INDEX_MISMATCHES} (the most a sample \
                 gets; samples whose indexes are closer get less automatically)"
            );
            let si = proj_struct[pname];
            let tmpl = &structures[si].template;
            let slots = tmpl.slots();
            let auto = [
                p.i5_orientation == Orientation::Auto,
                p.i7_orientation == Orientation::Auto,
            ];
            let mut orientation = [p.i5_orientation, p.i7_orientation];
            for (k, slot) in [(0, Slot::I5), (1, Slot::I7)] {
                if auto[k] {
                    match chosen.iter().find(|c| c.0 == *pname && c.1 == slot) {
                        Some(c) => orientation[k] = c.2,
                        None => {
                            orientation[k] = Orientation::AsWritten;
                            unresolved = true;
                        }
                    }
                }
            }
            match p.index_required {
                IndexRequired::I5 | IndexRequired::I7 => {
                    let want = if p.index_required == IndexRequired::I5 {
                        Slot::I5
                    } else {
                        Slot::I7
                    };
                    ensure!(
                        slots.iter().any(|s| s.0 == want),
                        "project {pname}: index_required = {} but structure {} has no [{}]",
                        want.name(),
                        p.structure,
                        want.name()
                    );
                }
                _ => {}
            }
            let adapter_alts: Vec<String> = match tmpl.three_anchor().map(|(p, _)| &tmpl.three[p]) {
                Some(Element::Fixed { alts, .. }) => alts.iter().map(|a| a.name.clone()).collect(),
                _ => Vec::new(),
            };
            let trim = p
                .trim
                .or(structures[si].trim)
                .or(f.run.trim)
                .unwrap_or(true);
            let pi = projects.len();
            projects.push(Project {
                name: pname.clone(),
                structure: si,
                index_required: p.index_required,
                mismatches: p.index_mismatches,
                partial_reads: p.partial_reads.unwrap_or(f.run.partial_reads),
                trim,
                orientation,
                auto,
            });
            for e in &p.samples {
                ensure!(
                    safe_name(&e.id),
                    "sample id '{}' (project {pname}): use letters, digits, _ - . \
                     (it names files); keep the original in name = \"...\"",
                    e.id
                );
                ensure!(
                    !e.id.eq_ignore_ascii_case("Undetermined"),
                    "sample id 'Undetermined' is reserved"
                );
                ensure!(
                    !samples.iter().any(|s| s.id == e.id),
                    "sample id {} appears twice",
                    e.id
                );
                let mut index: [Option<Vec<u8>>; 2] = [None, None];
                let mut sheet: [Option<String>; 2] = [None, None];
                for (slot, given, orient) in [
                    (Slot::I5, &e.i5, orientation[0]),
                    (Slot::I7, &e.i7, orientation[1]),
                ] {
                    let in_template = slots.iter().find(|s| s.0 == slot);
                    match (given, in_template) {
                        (Some(g), Some(&(_, len))) => {
                            let what = format!("sample {} {}", e.id, slot.name());
                            let seq = dna(g, &what)?;
                            ensure!(
                                seq.len() == len,
                                "{what}: {} bases, structure {} has [{}:{len}]",
                                seq.len(),
                                p.structure,
                                slot.name()
                            );
                            index[slot_ix(slot)] = Some(match orient {
                                Orientation::Revcomp => revcomp(&seq),
                                _ => seq,
                            });
                            sheet[slot_ix(slot)] = Some(g.trim().to_string());
                        }
                        (None, Some(_)) => bail!(
                            "sample {}: structure {} reads an {}, but the sample has none",
                            e.id,
                            p.structure,
                            slot.name()
                        ),
                        (Some(_), None) => bail!(
                            "sample {}: has an {} but structure {} has no [{}]",
                            e.id,
                            slot.name(),
                            p.structure,
                            slot.name()
                        ),
                        (None, None) => {}
                    }
                }
                ensure!(
                    index.iter().any(Option::is_some),
                    "sample {}: no index; one sample without an index per structure is not \
                     supported yet",
                    e.id
                );
                if let Some(a) = &e.adapter_3p {
                    ensure!(
                        adapter_alts.contains(a),
                        "sample {}: adapter_3p = {a}, but the first 3' element of structure {} \
                         is {}",
                        e.id,
                        p.structure,
                        if adapter_alts.is_empty() {
                            "missing".to_string()
                        } else {
                            adapter_alts.join(" | ")
                        }
                    );
                }
                structures[si].samples.push(samples.len());
                samples.push(Sample {
                    id: e.id.clone(),
                    name: e.name.clone().unwrap_or_else(|| e.id.clone()),
                    project: pi,
                    structure: si,
                    s_num: samples.len() + 1,
                    index_pattern: [
                        index[0].as_deref().map(Pattern::new),
                        index[1].as_deref().map(Pattern::new),
                    ],
                    index_pattern_rc: [
                        index[0].as_deref().map(|x| Pattern::new(&revcomp(x))),
                        index[1].as_deref().map(|x| Pattern::new(&revcomp(x))),
                    ],
                    index,
                    sheet_index: sheet,
                    alone_on: [true, true],
                    adapter_3p: e.adapter_3p.clone(),
                    mismatches: p.index_mismatches,
                    index_required: p.index_required,
                    partial_reads: p.partial_reads.unwrap_or(f.run.partial_reads),
                    trim,
                });
            }
        }

        // Collisions within a structure, and which slots identify a sample on their own
        // (checked once auto orientations are known: placeholders could collide or hide one).
        // Two samples too close to tell apart with their mismatches both drop to
        // floor((d - 1) / 2), d the larger distance over the slots they have: an index close to
        // a neighbour gets fewer mismatches instead of the whole sheet being refused.
        let mut notes = Vec::new();
        for st in structures.iter().filter(|_| !unresolved) {
            let dist =
                |sa: &Sample, sb: &Sample, k: usize, cap: u32| match (&sa.index[k], &sb.index[k]) {
                    (Some(x), Some(y)) => Some(edit_distance(x, y, cap)),
                    _ => None,
                };
            // Each sample: floor((d - 1) / 2), d its distance to the nearest other sample (the
            // larger over the index slots both have; a slot only one of them has tells them
            // apart). Symmetric, so a read of either with that many errors never comes closer
            // to the other; computed from the sheet alone, so the order of samples is moot.
            let cap = 2 * MAX_INDEX_MISMATCHES + 1;
            let mut limit: Vec<u32> = st.samples.iter().map(|&a| samples[a].mismatches).collect();
            for (n, &a) in st.samples.iter().enumerate() {
                for (o, &b) in st.samples.iter().enumerate().skip(n + 1) {
                    let (sa, sb) = (&samples[a], &samples[b]);
                    let used: Vec<usize> = (0..2)
                        .filter(|&k| sa.index[k].is_some() || sb.index[k].is_some())
                        .collect();
                    let ds: Vec<Option<u32>> = used.iter().map(|&k| dist(sa, sb, k, cap)).collect();
                    if ds.iter().any(|d| d.is_none()) {
                        continue; // one has an index the other lacks
                    }
                    let far = ds.iter().flatten().copied().max().unwrap_or(0);
                    ensure!(
                        far > 0,
                        "samples {} and {} (structure {}) have the same indexes",
                        sa.id,
                        sb.id,
                        st.name
                    );
                    let m = (far - 1) / 2;
                    limit[n] = limit[n].min(m);
                    limit[o] = limit[o].min(m);
                }
            }
            for (n, &a) in st.samples.iter().enumerate() {
                samples[a].mismatches = limit[n];
            }
            // One line per project whose samples did not all get its index_mismatches.
            for (pi, p) in projects.iter().enumerate() {
                let mut by = [0usize; MAX_INDEX_MISMATCHES as usize + 1];
                for &a in st.samples.iter().filter(|&&a| samples[a].project == pi) {
                    by[samples[a].mismatches as usize] += 1;
                }
                if by[..p.mismatches as usize].iter().any(|&n| n > 0) {
                    let parts: Vec<String> = (0..=p.mismatches as usize)
                        .rev()
                        .filter(|&m| by[m] > 0)
                        .map(|m| format!("{m} for {} samples", by[m]))
                        .collect();
                    notes.push(format!(
                        "project {}: index mismatches per sample, from the distance to the \
                         nearest other sample (at most {}): {}",
                        p.name,
                        p.mismatches,
                        parts.join(", ")
                    ));
                }
            }
            for (n, &a) in st.samples.iter().enumerate() {
                for &b in &st.samples[n + 1..] {
                    let (sa, sb) = (&samples[a], &samples[b]);
                    let cap = sa.mismatches + sb.mismatches;
                    let close = [0, 1].map(|k| dist(sa, sb, k, cap).is_some_and(|d| d <= cap));
                    for (k, c) in close.into_iter().enumerate() {
                        if c {
                            samples[a].alone_on[k] = false;
                            samples[b].alone_on[k] = false;
                        }
                    }
                }
            }
        }

        Ok(Design {
            source: path.to_path_buf(),
            text: text.to_string(),
            input: f.run.input,
            output: f.run.output,
            lane: f.run.lane,
            min_trimmed_length: f.run.min_trimmed_length,
            max_index_chance: f.run.max_index_chance,
            constants,
            structures,
            projects,
            samples,
            unresolved,
            notes,
        })
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn loads_the_r3_example() {
        let p = Path::new(env!("CARGO_MANIFEST_DIR"))
            .join("docs/examples/20261123_SEQ1022_Q1_R3.rdb-convert.toml");
        let d = Design::load(&p).unwrap();
        assert_eq!(d.structures.len(), 2);
        assert_eq!(d.samples.len(), 11);
        let gex = &d.samples[0];
        assert_eq!(gex.id, "ABLG01_GEX");
        assert_eq!(gex.index[0].as_deref(), Some(b"TGTTATCGTT".as_slice())); // revcomp
        assert_eq!(gex.index[1].as_deref(), Some(b"GTCACGGGTG".as_slice()));
        assert!(gex.alone_on[0] && gex.alone_on[1]);
        let liu = &d.samples[2];
        assert_eq!(liu.index[0].as_deref(), Some(b"TCGCCTTA".as_slice()));
        assert_eq!(liu.index[1], None);
        assert_eq!(liu.s_num, 3);
    }

    /// `trim`: project, then structure (or a built-in's default), then run, then true.
    #[test]
    fn trim_per_project_and_structure() {
        let load = |run: &str, extra: &str| {
            let text = format!(
                "[run]\n{run}\n{extra}\n\
                 [projects.Plain]\nstructure = \"TruSeq_dual\"\n\
                 samples = [{{ id = \"a\", i5 = \"ACGTACGTAA\", i7 = \"TTGGCCAATT\" }}]\n\
                 [projects.Cells]\nstructure = \"TenX_3p\"\n\
                 samples = [{{ id = \"b\", i5 = \"GGTTAACCGG\", i7 = \"CATGCATGCA\" }}]\n\
                 [projects.Flex]\nstructure = \"TenX_Flex\"\ntrim = true\n\
                 samples = [{{ id = \"c\", i5 = \"TACGATCGAT\", i7 = \"AGTCAGTCAG\" }}]\n"
            );
            let d = Design::parse(&text, Path::new("t.toml")).unwrap();
            d.samples.iter().map(|s| s.trim).collect::<Vec<_>>()
        };
        // Default: trim, except 10x built-ins; a project's own setting wins.
        assert_eq!(load("", ""), [true, false, true]);
        // A run-wide setting does not override a built-in's default...
        assert_eq!(load("trim = true", ""), [true, false, true]);
        assert_eq!(load("trim = false", ""), [false, false, true]);
        // ...but a [structures] entry does.
        assert_eq!(
            load("", "[structures.TenX_3p]\ntrim = true"),
            [true, true, true]
        );
        // The three 10x built-ins parse; Flex allows either 3' adapter.
        let text = load_text_flex();
        let d = Design::parse(&text, Path::new("t.toml")).unwrap();
        assert_eq!(d.samples[0].adapter_3p.as_deref(), Some("SmallRNA_R2"));
    }

    fn load_text_flex() -> String {
        "[run]\n[projects.F]\nstructure = \"TenX_Flex\"\nsamples = [\n\
         { id = \"gex\", i5 = \"ACGTACGTAA\", i7 = \"TTGGCCAATT\", adapter_3p = \"SmallRNA_R2\" },\n\
         { id = \"gdo\", i5 = \"GGTTAACCGG\", i7 = \"CATGCATGCA\", adapter_3p = \"TruSeqR2\" },\n]\n\
         [projects.G]\nstructure = \"TenX_5p\"\n\
         samples = [{ id = \"v\", i5 = \"TACGATCGAT\", i7 = \"AGTCAGTCAG\" }]\n"
            .into()
    }

    fn with(project: &str) -> String {
        format!("[run]\n[structures.S]\ntemplate = \"{{P5}} [i5:8] {{TruSeqR1}} [ins]\"\n{project}")
    }

    #[test]
    fn rejects_problems() {
        let p = Path::new("x.toml");
        let ok = with(
            "[projects.A]\nstructure = \"S\"\nsamples = [{ id = \"a\", i5 = \"ACGTACGT\" }, { id = \"b\", i5 = \"TTTTGGGG\" }]",
        );
        assert!(Design::parse(&ok, p).is_ok());
        let close = with(
            "[projects.A]\nstructure = \"S\"\nsamples = [{ id = \"a\", i5 = \"ACGTACGT\" }, { id = \"b\", i5 = \"ACGTACGA\" }]",
        );
        // One edit apart: both drop to 0.
        let d = Design::parse(&close, p).unwrap();
        assert!(d.samples.iter().all(|s| s.mismatches == 0));
        assert_eq!(d.notes.len(), 1);
        // Far apart (8 edits): both get the default 1, or 2 when set; 3 is refused.
        let all = |t: &str, m: u32| {
            Design::parse(t, p)
                .unwrap()
                .samples
                .iter()
                .all(|s| s.mismatches == m)
        };
        assert!(all(&ok, 1));
        let two = ok.replace(
            "structure = \"S\"",
            "structure = \"S\"\nindex_mismatches = 2",
        );
        assert!(all(&two, 2));
        // Symmetric and order-free: c is 2 edits from b, which is 1 edit from a. A read of b
        // with one error can sit 1 edit from c, so c gets 0 too (not 1 because b is at 0).
        let chain = with(
            "[projects.A]\nstructure = \"S\"\nindex_mismatches = 1\nsamples = [{ id = \"a\", i5 = \"ACGTACGT\" }, { id = \"b\", i5 = \"ACGTACGA\" }, { id = \"c\", i5 = \"ACGTCCTA\" }]",
        );
        let d = Design::parse(&chain, p).unwrap();
        assert!(
            d.samples.iter().all(|s| s.mismatches == 0),
            "{:?}",
            d.samples.iter().map(|s| s.mismatches).collect::<Vec<_>>()
        );
        let three = ok.replace(
            "structure = \"S\"",
            "structure = \"S\"\nindex_mismatches = 3",
        );
        assert!(Design::parse(&three, p).is_err());
        let same = with(
            "[projects.A]\nstructure = \"S\"\nsamples = [{ id = \"a\", i5 = \"ACGTACGT\" }, { id = \"b\", i5 = \"ACGTACGT\" }]",
        );
        assert!(Design::parse(&same, p).is_err());
        let space = with(
            "[projects.A]\nstructure = \"S\"\nsamples = [{ id = \"a b\", i5 = \"ACGTACGT\" }]",
        );
        assert!(Design::parse(&space, p).is_err());
        let wrong_len =
            with("[projects.A]\nstructure = \"S\"\nsamples = [{ id = \"a\", i5 = \"ACGTACG\" }]");
        assert!(Design::parse(&wrong_len, p).is_err());
        let typo = with(
            "[projects.A]\nstructure = \"S\"\nindex_mismatch = 1\nsamples = [{ id = \"a\", i5 = \"ACGTACGT\" }]",
        );
        assert!(Design::parse(&typo, p).is_err());
        let undefined =
            "[run]\n[projects.A]\nstructure = \"T\"\nsamples = [{ id = \"a\", i5 = \"ACGTACGT\" }]";
        assert!(Design::parse(undefined, p).is_err());
    }
}
