//! Read-structure templates, e.g.
//!
//! ```text
//! [lead:0-10] {P5} [i5:10] {TruSeqR1} [ins] ({TruSeqR2}|{SmallRNA_R2}) [i7:10] {P7rc}?
//! ```
//!
//! Elements, separated by spaces, in the order they appear in the read:
//!
//! | Element | Meaning |
//! |---|---|
//! | `[lead:A-B]` | A-B leading bases (the runway): tolerated, measured, trimmed; first only |
//! | `{NAME}` / `{NAME~K}` | a named constant, found with up to K edits (default: a share of its length, see [`ErrorRates`]) |
//! | `({A}\|{B})` | one of several constants (e.g. per-library 3' adapters) |
//! | `[i5:N]`, `[i7:N]` | an N-base index, compared with the sample's index |
//! | `[ins]` | the insert: what is written out; exactly one |
//! | `?` suffix | optional. Every element after `[ins]` is optional anyway (reads can end early) |
//!
//! A template is written for molecules read from its first element. [`Template::reversed`]
//! derives the template for the same molecules read from the other end (`strands = "both"`).

use anyhow::{Context, Result, bail, ensure};
use indexmap::IndexMap;

use crate::align::{Pattern, revcomp};

#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub enum Slot {
    I5,
    I7,
}

impl Slot {
    pub fn name(self) -> &'static str {
        match self {
            Slot::I5 => "i5",
            Slot::I7 => "i7",
        }
    }
}

/// One alternative of a constant element.
#[derive(Debug, Clone)]
pub struct Constant {
    pub name: String,
    pub pattern: Pattern,
    pub max_edits: u32,
    /// Edits given in the template (`{NAME~K}`), kept when the template is reversed.
    pub fixed_k: Option<u32>,
    /// First 5' constant only: its suffixes, longest first, with the edits each may carry
    /// (one per 6 bases), for reads that start inside it (see [`MIN_CLIP`]).
    pub clips: Vec<(Pattern, u32)>,
}

/// Shortest suffix of the first 5' constant accepted at the very start of a read. SBX reads
/// often begin a few bases into the runway or adapter; the index after it still decides.
pub const MIN_CLIP: usize = 5;

impl Constant {
    fn make_clips(&mut self) {
        let m = self.pattern.len();
        let seq = self.pattern.seq.clone();
        self.clips = (MIN_CLIP..m)
            .rev()
            .map(|l| {
                // One edit per 6 bases (a random read start rarely matches that well), never
                // more than the whole constant may carry.
                let k = ((l / 6) as u32).min(self.max_edits);
                (Pattern::new(&seq[m - l..]), k)
            })
            .collect();
    }
}

#[derive(Debug, Clone)]
pub enum Element {
    Lead { min: usize, max: usize },
    Fixed { alts: Vec<Constant>, optional: bool },
    Index { slot: Slot, len: usize },
    Insert,
}

/// Default edits allowed in constants, as a fraction of their length. Constants are only
/// landmarks for the indexes and the insert; the sample sheet decides. 5' constants are found
/// in narrow windows, where even 30% errors rarely match by chance (SBX reads carry many
/// errors in their first ~80 bases; 30% instead of 20% assigns 1.8% more CAT02 reads, 98.6%
/// of them to the library Illumina reads put them in); the 3' adapter is searched along the
/// whole insert, so it gets less.
#[derive(Debug, Clone, Copy)]
pub struct ErrorRates {
    pub five: f64,
    pub three: f64,
}

impl Default for ErrorRates {
    fn default() -> Self {
        ErrorRates {
            five: 0.3,
            three: 0.15,
        }
    }
}

#[derive(Debug, Clone)]
pub struct Template {
    pub text: String,
    /// Elements before the insert (lead first, if any).
    pub five: Vec<Element>,
    /// Elements after the insert.
    pub three: Vec<Element>,
    pub rates: ErrorRates,
    /// `[keep:i5:N]` right before `[ins]`: the index identifies the read but is part of the
    /// insert (an amplicon's primer), so the insert starts where it starts.
    pub keep_five: bool,
    /// `{keep:NAME}` as the only element after `[ins]`: the template's own last bases (an
    /// oligo's end, an amplicon's reverse primer). Finding it makes the read full, and it
    /// stays in the insert. Nothing after `[ins]` at all: reads are `open` (end unknowable).
    pub keep_three: bool,
}

impl Template {
    /// The 3' adapter: position in `three` of the first constant after the insert, and the
    /// total length of the indexes between the insert and it (native SBX reads carry a sample
    /// id right after the insert: `[ins] [i7:12] {End}`).
    pub fn three_anchor(&self) -> Option<(usize, usize)> {
        let mut before = 0;
        for (p, e) in self.three.iter().enumerate() {
            match e {
                Element::Fixed { .. } => return Some((p, before)),
                Element::Index { len, .. } => before += len,
                _ => return None,
            }
        }
        None
    }

    pub fn slots(&self) -> Vec<(Slot, usize)> {
        self.five
            .iter()
            .chain(&self.three)
            .filter_map(|e| match e {
                Element::Index { slot, len } => Some((*slot, *len)),
                _ => None,
            })
            .collect()
    }

    pub fn lead(&self) -> Option<(usize, usize)> {
        match self.five.first() {
            Some(Element::Lead { min, max }) => Some((*min, *max)),
            _ => None,
        }
    }

    pub fn parse(
        text: &str,
        constants: &IndexMap<String, String>,
        rates: ErrorRates,
    ) -> Result<Template> {
        let mut five = Vec::new();
        let mut three = Vec::new();
        let mut seen_insert = false;
        let rate = |three: bool| if three { rates.three } else { rates.five };
        let (mut keep_five_at, mut keep_three_at) = (None, None);
        for (n, word) in text.split_whitespace().enumerate() {
            // `[keep:..]` / `{keep:..}`: found but left in the insert.
            let (owned, keep) = if let Some(r) = word.strip_prefix("[keep:") {
                (format!("[{r}"), true)
            } else if let Some(r) = word.strip_prefix("{keep:") {
                (format!("{{{r}"), true)
            } else {
                (word.to_string(), false)
            };
            if keep {
                if seen_insert {
                    keep_three_at = Some(three.len());
                } else {
                    keep_five_at = Some(five.len());
                }
            }
            let tok = owned.as_str();
            let (tok, optional) = match tok.strip_suffix('?') {
                Some(t) => (t, true),
                None => (tok, false),
            };
            let el = if let Some(inner) = tok.strip_prefix('[').and_then(|t| t.strip_suffix(']')) {
                parse_bracket(inner, n)?
            } else if let Some(inner) = tok.strip_prefix('(').and_then(|t| t.strip_suffix(')')) {
                let alts = inner
                    .split('|')
                    .map(|a| parse_constant(a, constants, rate(seen_insert)))
                    .collect::<Result<Vec<_>>>()?;
                ensure!(
                    alts.len() >= 2,
                    "'{tok}': alternatives need at least two constants"
                );
                Element::Fixed { alts, optional }
            } else if tok.starts_with('{') {
                Element::Fixed {
                    alts: vec![parse_constant(tok, constants, rate(seen_insert))?],
                    optional,
                }
            } else {
                bail!("template element '{tok}' not understood (expected [..], {{..}} or (..|..))")
            };
            if optional && !matches!(el, Element::Fixed { .. }) {
                bail!("'{tok}?': only constants can be optional");
            }
            match el {
                Element::Insert => {
                    ensure!(!seen_insert, "template has more than one [ins]");
                    seen_insert = true;
                }
                el if seen_insert => three.push(el),
                el => five.push(el),
            }
        }
        ensure!(seen_insert, "template has no [ins]");
        if let Some(p) = keep_five_at {
            ensure!(
                p + 1 == five.len() && matches!(five[p], Element::Index { .. }),
                "[keep:..] before [ins] must be an index right before [ins] ([keep:i5:N] [ins])"
            );
        }
        if let Some(p) = keep_three_at {
            ensure!(
                p == 0 && three.len() == 1 && matches!(three[0], Element::Fixed { .. }),
                "{{keep:..}} after [ins] must be the only element after it ([ins] {{keep:NAME}})"
            );
        }
        let mut t = Template {
            text: text.to_string(),
            five,
            three,
            rates,
            keep_five: keep_five_at.is_some(),
            keep_three: keep_three_at.is_some(),
        };
        t.check()?;
        t.prepare_clips();
        Ok(t)
    }

    /// The same molecules read from the other end: elements in reverse order, constants
    /// reverse-complemented, the lead kept first. Constants on the new 5' side are required
    /// (they anchor the read) and get the 5' error rate; those on the new 3' side the 3' rate.
    /// Index slots keep their names; the reads hold their reverse complements.
    pub fn reversed(&self) -> Result<Template> {
        let flip = |e: &Element, side_rate: f64, optional: bool| -> Element {
            match e {
                Element::Fixed { alts, .. } => Element::Fixed {
                    alts: alts
                        .iter()
                        .map(|a| {
                            let seq = revcomp(&a.pattern.seq);
                            Constant {
                                name: format!("rc:{}", a.name),
                                max_edits: a.fixed_k.unwrap_or_else(|| {
                                    (seq.len() as f64 * side_rate).round() as u32
                                }),
                                pattern: Pattern::new(&seq),
                                fixed_k: a.fixed_k,
                                clips: Vec::new(),
                            }
                        })
                        .collect(),
                    optional,
                },
                other => other.clone(),
            }
        };
        ensure!(
            !self.three.is_empty(),
            "strands = \"both\" needs elements after [ins]: they are what a read from the \
             other end starts with"
        );
        let mut five = Vec::new();
        if let Some(l @ Element::Lead { .. }) = self.five.first() {
            five.push(l.clone());
        }
        five.extend(
            self.three
                .iter()
                .rev()
                .map(|e| flip(e, self.rates.five, false)),
        );
        let three: Vec<Element> = self
            .five
            .iter()
            .rev()
            .filter(|e| !matches!(e, Element::Lead { .. }))
            .map(|e| flip(e, self.rates.three, false))
            .collect();
        let mut words: Vec<String> = five.iter().map(render).collect();
        words.push("[ins]".into());
        words.extend(three.iter().map(render));
        ensure!(
            !self.keep_five && !self.keep_three,
            "keep: elements need strands = \"forward\""
        );
        let mut t = Template {
            text: words.join(" "),
            five,
            three,
            rates: self.rates,
            keep_five: false,
            keep_three: false,
        };
        t.check()
            .with_context(|| format!("reversed template {}", t.text))?;
        t.prepare_clips();
        Ok(t)
    }

    /// Prepare the first 5' constant for reads that start inside it, when it is the only
    /// required 5' constant (runway-anchored designs). With a second one, a damaged first
    /// constant is placed from it instead (one landmark), and clipping would only cost time.
    fn prepare_clips(&mut self) {
        let required = self
            .five
            .iter()
            .filter(|e| {
                matches!(
                    e,
                    Element::Fixed {
                        optional: false,
                        ..
                    }
                )
            })
            .count();
        if required != 1 {
            return;
        }
        if let Some(Element::Fixed { alts, .. }) = self
            .five
            .iter_mut()
            .find(|e| !matches!(e, Element::Lead { .. }))
        {
            alts.iter_mut().for_each(Constant::make_clips);
        }
    }

    /// Does the template carry an index after the insert (read even when the 5' end is lost)?
    pub fn has_three_index(&self) -> bool {
        self.three
            .iter()
            .any(|e| matches!(e, Element::Index { .. }))
    }

    /// Rules the matcher relies on.
    fn check(&self) -> Result<()> {
        let slots = self.slots();
        for s in [Slot::I5, Slot::I7] {
            ensure!(
                slots.iter().filter(|x| x.0 == s).count() <= 1,
                "{} appears more than once",
                s.name()
            );
        }
        // 5' side: a fixed element must come before any index, so indexes are anchored.
        let mut anchored = false;
        for e in &self.five {
            match e {
                Element::Fixed { optional, .. } => anchored |= !optional,
                Element::Index { slot, .. } => ensure!(
                    anchored,
                    "{} must follow a required constant (it needs an anchor)",
                    slot.name()
                ),
                Element::Lead { .. } => {}
                Element::Insert => unreachable!(),
            }
        }
        ensure!(anchored, "the 5' side needs at least one required constant");
        // 3' side: a constant (the 3' adapter) marks where the insert ends; indexes may sit
        // between the insert and it, placed back from it.
        if !self.three.is_empty() {
            ensure!(
                self.three_anchor().is_some(),
                "after [ins], a constant (the 3' adapter) must come, possibly after indexes \
                 (e.g. [ins] {{R2}} [i7:10] {{P7rc}} or [ins] [i7:12] {{End}})"
            );
        }
        Ok(())
    }
}

fn render(e: &Element) -> String {
    match e {
        Element::Lead { min, max } => format!("[lead:{min}-{max}]"),
        Element::Index { slot, len } => format!("[{}:{len}]", slot.name()),
        Element::Insert => "[ins]".into(),
        Element::Fixed { alts, optional } => {
            let one = |a: &Constant| match a.fixed_k {
                Some(k) => format!("{{{}~{k}}}", a.name),
                None => format!("{{{}}}", a.name),
            };
            let body = if alts.len() == 1 {
                one(&alts[0])
            } else {
                format!("({})", alts.iter().map(one).collect::<Vec<_>>().join("|"))
            };
            if *optional { body + "?" } else { body }
        }
    }
}

fn parse_bracket(inner: &str, position: usize) -> Result<Element> {
    if inner == "ins" {
        return Ok(Element::Insert);
    }
    let (kind, arg) = inner
        .split_once(':')
        .ok_or_else(|| anyhow::anyhow!("'[{inner}]': expected [kind:length]"))?;
    match kind {
        "lead" => {
            ensure!(position == 0, "[lead:..] must be the first element");
            let (a, b) = arg.split_once('-').unwrap_or((arg, arg));
            let (min, max): (usize, usize) = (a.trim().parse()?, b.trim().parse()?);
            ensure!(min <= max && max <= 64, "[lead:{arg}]: need A <= B <= 64");
            Ok(Element::Lead { min, max })
        }
        "i5" | "i7" => {
            let len: usize = arg.parse()?;
            ensure!((4..=24).contains(&len), "[{inner}]: index length 4-24");
            let slot = if kind == "i5" { Slot::I5 } else { Slot::I7 };
            Ok(Element::Index { slot, len })
        }
        "umi" | "cb" => bail!("[{inner}]: UMIs and cell barcodes are not supported yet"),
        _ => bail!("'[{inner}]': unknown element (lead, i5, i7, ins)"),
    }
}

fn parse_constant(tok: &str, constants: &IndexMap<String, String>, rate: f64) -> Result<Constant> {
    let inner = tok
        .strip_prefix('{')
        .and_then(|t| t.strip_suffix('}'))
        .ok_or_else(|| anyhow::anyhow!("'{tok}': expected {{NAME}} or {{NAME~K}}"))?;
    let (name, k) = match inner.split_once('~') {
        Some((n, k)) => (n, Some(k.parse::<u32>()?)),
        None => (inner, None),
    };
    let seq = constants
        .get(name)
        .ok_or_else(|| anyhow::anyhow!("unknown constant {{{name}}}: define it in [constants]"))?;
    ensure!(
        (6..=64).contains(&seq.len()),
        "constant {name}: length {} (6-64 supported)",
        seq.len()
    );
    Ok(Constant {
        name: name.to_string(),
        pattern: Pattern::new(seq.as_bytes()),
        max_edits: k.unwrap_or_else(|| (seq.len() as f64 * rate).round() as u32),
        fixed_k: k,
        clips: Vec::new(),
    })
}

/// Constants known without a [constants] section (sequences as they appear in SBX reads).
pub fn builtin_constants() -> IndexMap<String, String> {
    [
        ("P5", "AATGATACGGCGACCACCGAGATCTACAC"),
        ("P7rc", "ATCTCGTATGCCGTCTTCTGCTTG"),
        ("TruSeqR1", "ACACTCTTTCCCTACACGACGCTCTTCCGATCT"),
        ("TruSeqR2", "AGATCGGAAGAGCACACGTCTGAACTCCAGTCAC"),
        ("SmallRNA_R2", "TGGAATTCTCGGGTGCCAAGGAACTCCAGTCAC"),
        ("NexteraR1", "TCGTCGGCAGCGTCAGATGTGTATAAGAGACAG"),
        // Single-index TruSeq universal adapter: P5 runs straight into Read 1 (sharing ACAC).
        (
            "TruSeq_P5R1",
            "AATGATACGGCGACCACCGAGATCTACACTCTTTCCCTACACGACGCTCTTCCGATCT",
        ),
        // TruSeq Small RNA 5' adapter (RA5), right after P5.
        ("SmallRNA_5p", "GTTCAGAGTTCTACAGTCCGACGATC"),
        ("Nextera_3p", "CTGTCTCTTATACACATCTCCGAGCCCACGAGAC"),
    ]
    .into_iter()
    .map(|(k, v)| (k.to_string(), v.to_string()))
    .collect()
}

/// Read structures known by name. `[i5:*]` / `[i7:*]` take their length from the project's
/// samples. Named by adapter family: DNA and RNA kits share these (TruSeq DNA, TruSeq Stranded
/// mRNA/Total RNA use TruSeq adapters; Nextera XT/DNA Flex, Illumina DNA Prep and Illumina
/// Stranded mRNA/Total RNA with IDT for Illumina UD indexes use Nextera adapters). An SBX read
/// covers the whole molecule, so Illumina single-end and paired-end libraries share them too.
pub fn builtin_structures() -> IndexMap<String, String> {
    [
        (
            "TruSeq_dual",
            "[lead:0-10] {P5} [i5:*] {TruSeqR1} [ins] {TruSeqR2} [i7:*] {P7rc}?",
        ),
        (
            "TruSeq_single",
            "[lead:0-10] {TruSeq_P5R1} [ins] {TruSeqR2} [i7:*] {P7rc}?",
        ),
        (
            "Nextera_dual",
            "[lead:0-10] {P5} [i5:*] {NexteraR1} [ins] {Nextera_3p} [i7:*] {P7rc}?",
        ),
        (
            "TruSeq_smallRNA",
            "[lead:0-10] {P5} {SmallRNA_5p} [ins] {SmallRNA_R2} [i7:*] {P7rc}?",
        ),
        // 10x Genomics, dual index. 3' and 5' kits differ only inside the insert (3': cell
        // barcode 16 + UMI 12; 5': cell barcode 16 + UMI 10 + TSO), which is not parsed yet.
        (
            "TenX_3p",
            "[lead:0-10] {P5} [i5:*] {TruSeqR1} [ins] {TruSeqR2} [i7:*] {P7rc}?",
        ),
        (
            "TenX_5p",
            "[lead:0-10] {P5} [i5:*] {TruSeqR1} [ins] {TruSeqR2} [i7:*] {P7rc}?",
        ),
        // 10x Flex v2: gene expression ends in small RNA R2, feature barcode / guide (GDO)
        // libraries in TruSeq R2; give each sample's `adapter_3p` to check which it has.
        (
            "TenX_Flex",
            "[lead:0-10] {P5} [i5:*] {TruSeqR1} [ins] ({SmallRNA_R2}|{TruSeqR2}) [i7:*] {P7rc}?",
        ),
    ]
    .into_iter()
    .map(|(k, v)| (k.to_string(), v.to_string()))
    .collect()
}

/// Built-in default for `trim`, where it differs from the run's. 10x structures write whole
/// reads: single-cell tools find the cell barcode from the Read 1 primer (or a fixed position),
/// both lost or shifted by trimming.
pub fn builtin_trim(name: &str) -> Option<bool> {
    name.starts_with("TenX_").then_some(false)
}

#[cfg(test)]
mod tests {
    use super::*;

    fn consts() -> IndexMap<String, String> {
        let mut c = builtin_constants();
        c.insert("LiuR1".into(), "CGCGTATCCCTTGGAGAACCACCTTGTTGG".into());
        c
    }

    #[test]
    fn parses_dual_index_template() {
        let t = Template::parse(
            "[lead:0-10] {P5} [i5:10] {TruSeqR1} [ins] ({TruSeqR2}|{SmallRNA_R2}) [i7:10] {P7rc}?",
            &consts(),
            ErrorRates::default(),
        )
        .unwrap();
        assert_eq!(t.five.len(), 4);
        assert_eq!(t.three.len(), 3);
        assert_eq!(t.slots(), vec![(Slot::I5, 10), (Slot::I7, 10)]);
        assert_eq!(t.lead(), Some((0, 10)));
        match &t.three[0] {
            Element::Fixed { alts, .. } => {
                assert_eq!(alts.len(), 2);
                assert_eq!(alts[0].max_edits, 5); // 15% of 34
            }
            _ => panic!(),
        }
    }

    #[test]
    fn reverses_a_template() {
        let t = Template::parse(
            "[lead:0-10] {P5} [i5:10] {TruSeqR1} [ins] ({TruSeqR2}|{SmallRNA_R2}) [i7:10] {P7rc~3}?",
            &consts(),
            ErrorRates::default(),
        )
        .unwrap();
        let r = t.reversed().unwrap();
        assert_eq!(
            r.text,
            "[lead:0-10] {rc:P7rc~3} [i7:10] ({rc:TruSeqR2}|{rc:SmallRNA_R2}) [ins] \
             {rc:TruSeqR1} [i5:10] {rc:P5}"
        );
        match &r.five[1] {
            Element::Fixed { alts, optional } => {
                assert!(!optional);
                assert_eq!(alts[0].pattern.seq, b"CAAGCAGAAGACGGCATACGAGAT"); // P7
                assert_eq!(alts[0].max_edits, 3);
            }
            _ => panic!(),
        }
        match &r.five[3] {
            Element::Fixed { alts, .. } => assert_eq!(alts[0].max_edits, 10), // 30% of 34
            _ => panic!(),
        }
        // Nothing after the insert: cannot be read from the other end.
        let liu = Template::parse(
            "{P5} [i5:8] {LiuR1} [ins]",
            &consts(),
            ErrorRates::default(),
        );
        assert!(liu.unwrap().reversed().is_err());
    }

    #[test]
    fn builtins_parse() {
        for (name, text) in builtin_structures() {
            let t = Template::parse(
                &text.replace('*', "8"),
                &builtin_constants(),
                ErrorRates::default(),
            )
            .unwrap_or_else(|e| panic!("{name}: {e}"));
            t.reversed()
                .unwrap_or_else(|e| panic!("{name} reversed: {e}"));
        }
    }

    #[test]
    fn rejects_bad_templates() {
        let c = consts();
        assert!(Template::parse("{P5} [i5:8] {LiuR1}", &c, ErrorRates::default()).is_err()); // no insert
        assert!(Template::parse("[i5:8] {P5} [ins]", &c, ErrorRates::default()).is_err()); // unanchored index
        // An index right after the insert is placed back from the constant after it (native
        // SBX sample ids); without such a constant it cannot be placed.
        let t =
            Template::parse("{P5} [i5:8] [ins] [i7:8] {P7rc}", &c, ErrorRates::default()).unwrap();
        assert_eq!(t.three_anchor(), Some((1, 8)));
        assert!(t.reversed().is_ok());
        assert!(Template::parse("{P5} [ins] [i7:8]", &c, ErrorRates::default()).is_err());
        assert!(Template::parse("{P5} {Nope} [ins]", &c, ErrorRates::default()).is_err());
        assert!(Template::parse("{P5~2} [i5:8] {LiuR1} [ins]", &c, ErrorRates::default()).is_ok());
    }
}
