//! Per-read demultiplexing: find the read structure, read the indexes, decide full or partial,
//! assign a sample, trim.
//!
//! 1. 5' side, for each structure: find each constant in a window placed by the elements
//!    before it (the first one within the lead range). An index is whatever lies between the
//!    constants around it, so SBX insertions and deletions shift it without breaking it.
//!    The structure with the fewest edits wins; ties go to the one whose indexes match.
//! 2. 3' side: look for the 3' adapter anywhere after the insert start. Found, or a prefix of
//!    at least `min_adapter_overlap` bases at the very end of the read: the read is **full**
//!    and the insert ends there. Failing that, a later constant (e.g. P7) also marks the end.
//!    Otherwise the read stopped inside the insert: **partial**.
//! 3. Each sample's index is searched for within its slot, widened by `INDEX_WIDEN` bases
//!    each side (constants' ends shift by a base or two when an error sits at the junction),
//!    allowing the project's mismatches (edits); the best unique match wins, under the
//!    project's `index_required` rule.
//!
//! With `strands = "both"` a structure's reversed template (the molecule read from its other
//! end) is tried as well, as if it were one more structure; such reads have `reverse` set and
//! their indexes are compared with the reverse complements of the samples' indexes.

use std::ops::Range;

use crate::align::{Pattern, revcomp};
use crate::config::{Design, IndexRequired, Orientation, PartialReads, slot_ix};
use crate::fastidx::SlotTable;
use crate::template::{Element, Slot, Template};

/// Reads in which some sample's index was seen each way, for one auto (project, slot).
#[derive(Debug, Clone)]
pub struct OrientationVote {
    pub project: usize,
    pub slot: Slot,
    /// Reads of the project's structure in which the slot was read.
    pub reads: u64,
    pub as_written: u64,
    pub revcomp: u64,
    /// Too few matching reads to tell: as_written was used.
    pub fallback: bool,
}

impl OrientationVote {
    /// The winner, if it is clear: at least 100 reads and 5x the other orientation.
    pub fn decide(&self) -> Option<Orientation> {
        let (a, r) = (self.as_written, self.revcomp);
        if a >= 100 && a >= 5 * r {
            Some(Orientation::AsWritten)
        } else if r >= 100 && r >= 5 * a {
            Some(Orientation::Revcomp)
        } else {
            None
        }
    }
}

/// Slack (bases) around where a constant is expected, for SBX insertions and deletions.
const SLACK: usize = 3;
/// Bases added each side of an index slot before searching it for a sample's index.
const INDEX_WIDEN: usize = 2;

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Reason {
    Assigned,
    NoStructure,
    EndsIn5p,
    StartsInInsert,
    LowComplexity,
    AmbiguousStructure,
    IndexMissing,
    NoIndexMatch,
    IndexConflict,
    IndexAmbiguous,
}

pub const REASONS: [Reason; 10] = [
    Reason::Assigned,
    Reason::NoStructure,
    Reason::EndsIn5p,
    Reason::StartsInInsert,
    Reason::LowComplexity,
    Reason::AmbiguousStructure,
    Reason::IndexMissing,
    Reason::NoIndexMatch,
    Reason::IndexConflict,
    Reason::IndexAmbiguous,
];

impl Reason {
    pub fn name(self) -> &'static str {
        match self {
            Reason::Assigned => "assigned",
            Reason::NoStructure => "no_structure",
            Reason::EndsIn5p => "ends_in_5p_adapter",
            Reason::StartsInInsert => "starts_in_insert",
            Reason::LowComplexity => "low_complexity",
            Reason::AmbiguousStructure => "ambiguous_structure",
            Reason::IndexMissing => "index_missing",
            Reason::NoIndexMatch => "no_index_match",
            Reason::IndexConflict => "index_conflict",
            Reason::IndexAmbiguous => "index_ambiguous",
        }
    }
    pub fn describe(self) -> &'static str {
        match self {
            Reason::Assigned => "assigned to a sample",
            Reason::NoStructure => "no read structure found at either end",
            Reason::EndsIn5p => "the read ends inside the 5' adapters (no insert)",
            Reason::StartsInInsert => {
                "no 5' side; a 3' adapter was found, but no sample from the index after it"
            }
            Reason::LowComplexity => "no structure; low complexity (homopolymer or 2-base)",
            Reason::AmbiguousStructure => "two structures fit equally well",
            Reason::IndexMissing => "a required index was not read (read too short)",
            Reason::NoIndexMatch => "indexes match no sample",
            Reason::IndexConflict => "i5 and i7 match different samples",
            Reason::IndexAmbiguous => "indexes match two samples equally well",
        }
    }
}

#[derive(Debug, Clone, Default)]
struct Five {
    insert_start: usize,
    lead: usize,
    idx: [Option<Range<usize>>; 2],
    edits: u32,
    /// Which alternative the last constant before the insert matched (for reversed templates
    /// this is the 3' adapter).
    last_alt: Option<u8>,
    /// A required 5' constant was not found; the indexes were placed from its neighbour.
    one_landmark: bool,
    /// The read starts inside the first 5' constant.
    clipped: bool,
}

#[derive(Debug, Clone, Default)]
struct Three {
    insert_end: usize,
    full: bool,
    idx: [Option<Range<usize>>; 2],
    /// Which 3' adapter alternative was seen.
    alt: Option<u8>,
    /// Only a prefix of the 3' adapter, at the very end of the read.
    tail_only: bool,
    /// The whole 3' adapter, ending the read, found with the looser END_RATE_3P.
    end_anchored: bool,
    /// The template has nothing after the insert: whether the read reached the end of the
    /// molecule cannot be known.
    open: bool,
}

/// What happened to one read.
#[derive(Debug, Clone)]
pub struct Call {
    pub reason: Reason,
    pub structure: Option<usize>,
    pub sample: Option<usize>,
    pub full: bool,
    pub insert: Range<usize>,
    pub lead: usize,
    pub idx: [Option<Range<usize>>; 2],
    /// Total index edit distance of the assignment.
    pub dist: u32,
    /// Slots the assignment used.
    pub used: [bool; 2],
    /// Which 3' adapter alternative was seen (index into the forward template's alternatives).
    pub alt: Option<u8>,
    /// Matched the structure's reversed template (read from the other end).
    pub reverse: bool,
    /// One required 5' constant was not found; the indexes were placed from the other.
    pub one_landmark: bool,
    /// The read starts inside the first 5' constant (its suffix was found at the read start).
    pub clipped: bool,
    /// No 5' side at all: the read starts inside the insert, and was placed from its 3'
    /// adapter and assigned by the index after it (`rescue_3p`).
    pub five_missing: bool,
    /// Full only by the 3' adapter ending the read with more edits (`END_RATE_3P`).
    pub end_anchored: bool,
    /// Nothing after the insert in the template: neither full nor partial.
    pub open: bool,
}

impl Call {
    /// Read class: 0 partial, 1 full, 2 open.
    pub fn class(&self) -> usize {
        if self.full {
            1
        } else if self.open {
            2
        } else {
            0
        }
    }
}

fn find_alts(
    alts: &[crate::template::Constant],
    read: &[u8],
    lo: usize,
    hi: usize,
) -> Option<(crate::align::Hit, u8)> {
    let (lo, hi) = (lo.min(read.len()), hi.min(read.len()));
    if hi <= lo {
        return None;
    }
    let mut best: Option<(crate::align::Hit, u8)> = None;
    for (i, a) in alts.iter().enumerate() {
        if let Some(mut h) = a.pattern.find(&read[lo..hi], a.max_edits) {
            h.start += lo;
            h.end += lo;
            let better = match &best {
                None => true,
                Some((b, _)) => (h.edits, h.start) < (b.edits, b.start),
            };
            if better {
                best = Some((h, i as u8));
            }
        }
    }
    best
}

/// The longest suffix of one of `alts` at the start of `read`: (end, edits, alternative).
fn clip_alts(alts: &[crate::template::Constant], read: &[u8]) -> Option<(usize, u32, u8)> {
    let mut best: Option<(usize, usize, u32, u8)> = None; // (suffix len, end, edits, alt)
    for (i, a) in alts.iter().enumerate() {
        for (p, k) in &a.clips {
            if best.is_some_and(|b| b.0 >= p.len()) {
                break;
            }
            if let Some((end, d)) = p.prefix_match(read, *k) {
                best = Some((p.len(), end, d, i as u8));
                break;
            }
        }
    }
    best.map(|(_, end, d, alt)| (end, d, alt))
}

fn alt_len(alts: &[crate::template::Constant]) -> usize {
    alts[0].pattern.len()
}

fn alt_k(alts: &[crate::template::Constant]) -> usize {
    alts.iter().map(|a| a.max_edits as usize).max().unwrap_or(0)
}

/// The 5' side of a read: every required constant found, or failing that, all but one of
/// them (`one_landmark`): adapters are only landmarks for the indexes and the insert, and SBX
/// reads often damage one beyond recognition. An index next to the missing constant is placed
/// from the constant on its other side; the sample sheet then decides whether it is real.
fn parse_five(t: &Template, read: &[u8]) -> Option<Five> {
    if let Some(f) = parse_five_skipping(t, read, None, false) {
        return Some(f);
    }
    let required = t.five.iter().enumerate().filter(|(_, e)| {
        matches!(
            e,
            Element::Fixed {
                optional: false,
                ..
            }
        )
    });
    let mut best: Option<Five> = None;
    for (i, _) in required {
        if let Some(f) = parse_five_skipping(t, read, Some(i), false)
            && best.as_ref().is_none_or(|b| f.edits < b.edits)
        {
            best = Some(f);
        }
    }
    // Last, a read starting inside the first constant (after the one-landmark parses: with
    // a second constant, a damaged first one is better placed from it).
    best.or_else(|| parse_five_skipping(t, read, None, true))
}

/// `skip`: position in `t.five` of a required constant to treat as missing.
/// `clip`: the first constant may be cut short at the read start.
fn parse_five_skipping(t: &Template, read: &[u8], skip: Option<usize>, clip: bool) -> Option<Five> {
    let (lead_min, lead_max) = t.lead().unwrap_or((0, 0));
    let mut f = Five::default();
    let mut cur = 0usize;
    let mut first = true;
    let mut found_any = false;
    // The first constant was skipped: where it would have ended (range) and its length.
    let mut virtual_first: Option<(usize, usize, usize)> = None;
    let mut pending: Option<(usize, usize)> = None; // (slot ix, len)
    for (pos, e) in t.five.iter().enumerate() {
        match e {
            Element::Lead { .. } | Element::Insert => {}
            Element::Index { slot, len } => pending = Some((slot_ix(*slot), *len)),
            Element::Fixed { alts, optional } => {
                let (m, k) = (alt_len(alts), alt_k(alts));
                let gap = pending.map_or(0, |p| p.1);
                if skip == Some(pos) {
                    // Length of the missing constant: its shortest alternative (an inferred
                    // insert start may then keep an adapter base, but never loses insert).
                    let m = alts.iter().map(|a| a.pattern.len()).min().unwrap_or(m);
                    f.one_landmark = true;
                    f.edits += k as u32; // a full parse is preferred over this one
                    if first {
                        virtual_first = Some((lead_min + m, lead_max + m + k, m));
                    } else {
                        if let Some((s, n)) = pending.take() {
                            f.idx[s] = Some(cur..cur + n);
                        }
                        cur += gap + m;
                        if cur > read.len() {
                            return None;
                        }
                    }
                    first = false;
                    continue;
                }
                let (lo, hi) = if first {
                    (lead_min.saturating_sub(SLACK), lead_max + m + k + SLACK)
                } else if let Some((vlo, vhi, _)) = virtual_first {
                    (
                        (vlo + gap).saturating_sub(SLACK + k),
                        vhi + gap + m + k + SLACK,
                    )
                } else {
                    ((cur + gap).saturating_sub(SLACK), cur + gap + m + k + SLACK)
                };
                // With a constant missing, the ones left must match confidently (two thirds of
                // the usual allowance): a lone landmark found by chance would misplace the index.
                let mut hit = find_alts(alts, read, lo, hi)
                    .filter(|(h, _)| skip.is_none() || h.edits as usize * 3 <= k * 2);
                if hit.is_none() && first && clip {
                    // The read may start inside the first constant: its longest suffix found
                    // at the read start (one edit more than its own, so a whole constant
                    // elsewhere wins).
                    hit = clip_alts(alts, read).map(|(end, d, alt)| {
                        f.clipped = true;
                        (
                            crate::align::Hit {
                                start: 0,
                                end,
                                edits: d + 1,
                            },
                            alt,
                        )
                    });
                }
                match hit {
                    Some((h, alt)) => {
                        if let Some((s, n)) = pending.take() {
                            f.idx[s] = Some(if let Some((_, _, m0)) = virtual_first {
                                // Placed back from this constant: the index ends where it starts.
                                f.lead = h.start.saturating_sub(n + m0);
                                h.start.saturating_sub(n)..h.start
                            } else {
                                cur..h.start.max(cur)
                            });
                        } else if let Some((_, _, m0)) = virtual_first {
                            f.lead = h.start.saturating_sub(m0);
                        }
                        virtual_first = None;
                        if first {
                            f.lead = h.start;
                        }
                        found_any = true;
                        f.edits += h.edits;
                        f.last_alt = Some(alt);
                        cur = h.end;
                    }
                    None if *optional && !first && virtual_first.is_none() => {
                        f.last_alt = None;
                        if let Some((s, n)) = pending.take() {
                            f.idx[s] = Some(cur..cur + n);
                        }
                        cur += gap + m;
                        if cur > read.len() {
                            return None;
                        }
                    }
                    None => return None,
                }
                first = false;
            }
        }
    }
    if !found_any || virtual_first.is_some() {
        return None; // nothing found, or nothing after the skipped first constant to anchor on
    }
    if let Some((s, n)) = pending {
        if cur + n > read.len() {
            return None;
        }
        f.idx[s] = Some(cur..cur + n);
        if !t.keep_five {
            cur += n;
        }
    }
    f.insert_start = cur;
    Some(f)
}

/// Edits allowed, as a fraction of its length, for a 3' adapter that ends the read (see
/// `parse_three`), and how many bases may follow it.
const END_RATE_3P: f64 = 0.3;
const END_SLACK: usize = 5;

fn parse_three(t: &Template, read: &[u8], start: usize, min_overlap: usize) -> Three {
    let len = read.len();
    let mut th = Three {
        insert_end: len,
        full: false,
        ..Default::default()
    };
    let Some((p, pre)) = t.three_anchor() else {
        th.open = true; // no 3' element: nothing tells full from partial
        return th;
    };
    let Element::Fixed { alts, .. } = &t.three[p] else {
        unreachable!("three_anchor points at a constant")
    };
    // The 3' adapter starts at `a`: indexes between the insert and it (`pre` bases, native
    // SBX sample ids) end there, and the insert ends where they begin.
    let place = |th: &mut Three, a: usize| {
        let mut pos = a.saturating_sub(pre).max(start);
        th.insert_end = pos;
        for e in &t.three[..p] {
            if let Element::Index { slot, len: n } = e {
                th.idx[slot_ix(*slot)] = Some(pos..(pos + n).min(a.max(pos)));
                pos += n;
            }
        }
    };
    // 1. The 3' adapter itself, anywhere after the insert start.
    // A kept terminal sequence (`{keep:NAME}`) is the template's own end and stays in the
    // insert. Found inside the read with the strict allowance, the read ran on into another
    // molecule (SBX chimeras: oligo end, a few bases, the next runway): cut after it. At the
    // read end (step 1b) it only labels the read, so the looser END_RATE_3P (or `~K`) applies
    // and nothing is cut.
    let keep = t.keep_three;
    if let Some((h, alt)) = find_alts(alts, read, start, len) {
        place(&mut th, if keep { h.end } else { h.start });
        th.full = true;
        th.alt = Some(alt);
        walk_after(t, p, read, h.end, &mut th);
        return th;
    }
    // 1b. The whole adapter ending the read (within END_SLACK bases), where full reads of
    // short templates end: more edits allowed there (END_RATE_3P) than along the insert,
    // where a loose search cuts real inserts at chance matches. Not for `{NAME~K}`.
    let mut end_best: Option<(crate::align::Hit, u8)> = None;
    for (i, a) in alts.iter().enumerate() {
        let k = match (keep, a.fixed_k) {
            (true, Some(k)) => k,
            (false, Some(_)) => continue,
            _ => (a.pattern.len() as f64 * END_RATE_3P) as u32,
        };
        if let Some(mut h) = a.pattern.suffix_match(&read[start..], k, END_SLACK) {
            h.start += start;
            h.end += start;
            if end_best.as_ref().is_none_or(|(b, _)| h.edits < b.edits) {
                end_best = Some((h, i as u8));
            }
        }
    }
    if let Some((h, alt)) = end_best {
        // Kept: the insert runs to the read end (the few bases after it included).
        place(&mut th, if keep { len } else { h.start });
        th.full = true;
        th.alt = Some(alt);
        // Counted when the looser allowance was needed.
        th.end_anchored = h.edits > alts[alt as usize].max_edits;
        walk_after(t, p, read, h.end, &mut th);
        return th;
    }
    // 2. A prefix of it at the very end of the read (an adapter only: a kept terminal
    // sequence seen in part means the insert was not seen whole).
    if keep {
        return th;
    }
    let tail = &read[start..];
    let mut best: Option<(usize, u8)> = None;
    for (i, a) in alts.iter().enumerate() {
        if let Some(k) = a.pattern.end_overlap(tail, min_overlap)
            && best.is_none_or(|b| k > b.0)
        {
            best = Some((k, i as u8));
        }
    }
    if let Some((k, alt)) = best {
        place(&mut th, len - k);
        th.full = true;
        th.alt = Some(alt);
        th.tail_only = true;
        return th;
    }
    // 3. A later constant (adapter damaged beyond recognition): work back from it.
    let mut after_anchor = alt_len(alts); // bases from the adapter's start to this element
    for (q, e) in t.three.iter().enumerate().skip(p + 1) {
        match e {
            Element::Index { len: n, .. } => after_anchor += n,
            Element::Fixed { alts: later, .. } => {
                if let Some((h, _)) = find_alts(later, read, start, len) {
                    th.full = true;
                    place(&mut th, h.start.saturating_sub(after_anchor));
                    if let Some(Element::Index { slot, len: n }) = t.three.get(q - 1)
                        && q - 1 > p
                    {
                        th.idx[slot_ix(*slot)] = Some(h.start.saturating_sub(*n)..h.start);
                    }
                    return th;
                }
                after_anchor += alt_len(later);
            }
            _ => {}
        }
    }
    th
}

/// Read the 3' elements after the adapter at `three[p]` (indexes between constants).
fn walk_after(t: &Template, p: usize, read: &[u8], mut cur: usize, th: &mut Three) {
    let len = read.len();
    let mut pending: Option<(usize, usize)> = None;
    for e in t.three.iter().skip(p + 1) {
        match e {
            Element::Index { slot, len: n } => pending = Some((slot_ix(*slot), *n)),
            Element::Fixed { alts, .. } => {
                let (m, k) = (alt_len(alts), alt_k(alts));
                let gap = pending.map_or(0, |p| p.1);
                let lo = (cur + gap).saturating_sub(SLACK);
                match find_alts(alts, read, lo, cur + gap + m + k + SLACK) {
                    Some((h, _)) => {
                        if let Some((s, _)) = pending.take() {
                            th.idx[s] = Some(cur..h.start.max(cur));
                        }
                        cur = h.end;
                    }
                    None => break,
                }
            }
            _ => {}
        }
    }
    if let Some((s, n)) = pending
        && cur + n <= len
    {
        th.idx[s] = Some(cur..cur + n);
    }
}

/// Everything needed to classify reads; shared by all workers.
pub struct Demuxer {
    pub design: Design,
    /// How auto orientations were decided (empty if none).
    pub votes: Vec<OrientationVote>,
    /// Per structure: index lookup tables and how crowded each index slot is.
    pub fast: Vec<StructFast>,
}

/// Per structure: index lookup tables, and chance matches per slot.
pub struct StructFast {
    /// [forward, reversed][i5, i7]; None where no sample has the index or the table would be
    /// too large (then indexes are searched sample by sample).
    tables: [[Option<SlotTable>; 2]; 2],
    /// Share of random index windows (index length + 2 x INDEX_WIDEN) within some sample's
    /// allowance, per slot; None where no sample has the index.
    pub chance: [Option<f64>; 2],
    /// Chance above `max_index_chance`: a call resting on this index alone needs it exact,
    /// and a match with edits to another sample does not veto.
    pub dense: [bool; 2],
    /// [i5 read][i7 read]: does some sample (not index_required i5/i7) have none of its
    /// indexes read, which makes an unassigned read "missing"?
    unread_missing: [[bool; 2]; 2],
}

/// Random index windows drawn to estimate chance matches.
const CHANCE_WINDOWS: usize = 20_000;

impl StructFast {
    fn build(d: &Design, st: usize, budget: &mut usize) -> StructFast {
        let members = &d.structures[st].samples;
        let mut tables: [[Option<SlotTable>; 2]; 2] = Default::default();
        for (dir, rev) in [(0, false), (1, true)] {
            if rev && d.structures[st].reverse.is_none() {
                continue;
            }
            for (k, table) in tables[dir].iter_mut().enumerate() {
                let seqs: Vec<(usize, Vec<u8>, u32)> = members
                    .iter()
                    .enumerate()
                    .filter_map(|(n, &si)| {
                        let s = &d.samples[si];
                        let x = s.index[k].as_ref()?;
                        Some((n, if rev { revcomp(x) } else { x.clone() }, s.mismatches))
                    })
                    .collect();
                let list: Vec<(usize, &[u8], u32)> = seqs
                    .iter()
                    .map(|(n, x, m)| (*n, x.as_slice(), *m))
                    .collect();
                *table = SlotTable::build(&list, budget);
            }
        }
        // Chance matches: random ACGT windows the width the demultiplexer reads.
        let mut chance = [None; 2];
        let mut rng = 0x9E37_79B9_7F4A_7C15u64 ^ st as u64;
        for (k, c) in chance.iter_mut().enumerate() {
            let pats: Vec<(&Pattern, u32)> = members
                .iter()
                .filter_map(|&si| {
                    let s = &d.samples[si];
                    Some((s.index_pattern[k].as_ref()?, s.mismatches))
                })
                .collect();
            let Some(len) = members
                .iter()
                .filter_map(|&si| d.samples[si].index[k].as_ref())
                .map(|x| x.len())
                .max()
            else {
                continue;
            };
            let mut out = Vec::new();
            let mut hits = 0usize;
            let mut w = vec![b'A'; len + 2 * INDEX_WIDEN];
            for _ in 0..CHANCE_WINDOWS {
                for b in w.iter_mut() {
                    rng ^= rng << 13;
                    rng ^= rng >> 7;
                    rng ^= rng << 17;
                    *b = b"ACGT"[(rng >> 33) as usize % 4];
                }
                let hit = match &tables[0][k] {
                    Some(t) => {
                        t.lookup(&w, &mut out);
                        out.iter()
                            .any(|&(n, x)| x as u32 <= d.samples[members[n as usize]].mismatches)
                    }
                    None => pats.iter().any(|(p, m)| p.best(&w) <= *m),
                };
                hits += hit as usize;
            }
            *c = Some(hits as f64 / CHANCE_WINDOWS as f64);
        }
        let dense = [0, 1].map(|k| chance[k].is_some_and(|c| c > d.max_index_chance));
        let mut unread_missing = [[false; 2]; 2];
        for (r5, row) in unread_missing.iter_mut().enumerate() {
            for (r7, cell) in row.iter_mut().enumerate() {
                let read = [r5 == 1, r7 == 1];
                *cell = members.iter().any(|&si| {
                    let s = &d.samples[si];
                    !matches!(s.index_required, IndexRequired::I5 | IndexRequired::I7)
                        && !(0..2).any(|k| s.index[k].is_some() && read[k])
                });
            }
        }
        StructFast {
            tables,
            chance,
            dense,
            unread_missing,
        }
    }
}

impl Demuxer {
    pub fn new(design: Design) -> Self {
        let mut budget = crate::fastidx::MAX_ENTRIES;
        let fast = (0..design.structures.len())
            .map(|st| StructFast::build(&design, st, &mut budget))
            .collect();
        Demuxer {
            design,
            votes: Vec::new(),
            fast,
        }
    }

    /// Resolve auto orientations from `reads` (a sample from the start of the run).
    pub fn with_auto_orientation(design: Design, reads: &[Vec<u8>]) -> anyhow::Result<Self> {
        let probe = Demuxer::new(design);
        let mut votes = probe.orientation_votes(&[]);
        let parts: Vec<Vec<OrientationVote>> = std::thread::scope(|sc| {
            let probe = &probe;
            let handles: Vec<_> = reads
                .chunks(8192)
                .map(|c| sc.spawn(move || probe.orientation_votes(c)))
                .collect();
            handles.into_iter().map(|h| h.join().unwrap()).collect()
        });
        for part in parts {
            for (v, p) in votes.iter_mut().zip(part) {
                v.reads += p.reads;
                v.as_written += p.as_written;
                v.revcomp += p.revcomp;
            }
        }
        if votes.is_empty() {
            return Ok(probe);
        }
        let d = &probe.design;
        let mut choices = Vec::new();
        let mut bad = Vec::new();
        for v in votes.iter_mut() {
            if v.decide().is_none() && v.as_written.max(v.revcomp) < 100 {
                // The project is (nearly) absent from the sample: nothing to lose by guessing,
                // but say so.
                v.fallback = true;
                choices.push((v.project, v.slot, Orientation::AsWritten));
                continue;
            }
            let what = format!(
                "{} {}: {} reads read the slot; a sample index matched as written in {}, \
                 reverse-complemented in {}",
                d.projects[v.project].name,
                v.slot.name(),
                v.reads,
                v.as_written,
                v.revcomp
            );
            match v.decide() {
                Some(o) => choices.push((v.project, v.slot, o)),
                None => bad.push(what),
            }
        }
        anyhow::ensure!(
            bad.is_empty(),
            "cannot tell the index orientation (need 100+ reads and 5x the other way); set \
             it in the TOML:\n  {}",
            bad.join("\n  ")
        );
        let design = d.resolve_orientation(&choices)?;
        let mut dm = Demuxer::new(design);
        dm.votes = votes;
        Ok(dm)
    }

    /// Distances of the samples that may match, per slot: `None` where the sample has no
    /// such index or the slot was not read. Through the lookup tables when they exist and the
    /// windows are plain ACGT (then only samples within their allowance on some slot are
    /// listed, other distances capped at the table radius + 1); otherwise every sample of the
    /// structure, searched directly. Both give the same calls.
    fn candidates(
        &self,
        st: usize,
        rev: bool,
        obs: &[Option<&[u8]>; 2],
    ) -> Vec<(usize, [Option<u32>; 2])> {
        let d = &self.design;
        let members = &d.structures[st].samples;
        let pattern = |si: usize, k: usize| {
            let s = &d.samples[si];
            if rev {
                s.index_pattern_rc[k].as_ref()
            } else {
                s.index_pattern[k].as_ref()
            }
        };
        let tables = &self.fast[st].tables[rev as usize];
        let fast = (0..2).all(|k| {
            obs[k].is_none()
                || tables[k].is_some()
                || members.iter().all(|&si| pattern(si, k).is_none())
        });
        if fast {
            let mut found: [Vec<(u32, u8)>; 2] = [Vec::new(), Vec::new()];
            let mut ok = true;
            for k in 0..2 {
                if let (Some(w), Some(t)) = (obs[k], &tables[k]) {
                    ok &= t.lookup(w, &mut found[k]).is_some();
                }
            }
            if ok {
                let mut ns: Vec<u32> = found[0].iter().chain(&found[1]).map(|x| x.0).collect();
                ns.sort_unstable();
                ns.dedup();
                return ns
                    .into_iter()
                    .map(|n| {
                        let si = members[n as usize];
                        let mut dist = [None; 2];
                        for k in 0..2 {
                            if pattern(si, k).is_some() && obs[k].is_some() {
                                let cap = tables[k].as_ref().map_or(0, |t| t.m) + 1;
                                dist[k] = Some(
                                    found[k]
                                        .iter()
                                        .find(|x| x.0 == n)
                                        .map_or(cap, |x| x.1 as u32),
                                );
                            }
                        }
                        (si, dist)
                    })
                    .collect();
            }
        }
        members
            .iter()
            .map(|&si| {
                let mut dist = [None::<u32>; 2];
                for k in 0..2 {
                    if let (Some(bc), Some(o)) = (pattern(si, k), obs[k]) {
                        dist[k] = Some(bc.best(o));
                    }
                }
                (si, dist)
            })
            .collect()
    }

    fn assign(
        &self,
        st: usize,
        rev: bool,
        read: &[u8],
        idx: &[Option<Range<usize>>; 2],
        weak: bool,
    ) -> (Reason, Option<usize>, u32, [bool; 2]) {
        let d = &self.design;
        let widen = |r: &Range<usize>| {
            &read[r.start.saturating_sub(INDEX_WIDEN)..(r.end + INDEX_WIDEN).min(read.len())]
        };
        let obs: [Option<&[u8]>; 2] = [idx[0].as_ref().map(widen), idx[1].as_ref().map(widen)];
        let fx = &self.fast[st];
        // Dense slot (a random window often lies within some sample's allowance): a match
        // there with edits is evidence only when the other index agrees.
        let strong = |k: usize, dist: u32| !fx.dense[k] || dist == 0;
        let mut best: Option<(u32, usize, [bool; 2])> = None;
        let mut tie = false;
        // Samples left out of the candidates (no slot within allowance) can only make the
        // read "missing", when none of their indexes was read.
        let mut missing = fx.unread_missing[obs[0].is_some() as usize][obs[1].is_some() as usize];
        let mut matched_on = [false; 2]; // some sample matched on this slot alone
        let mut matched_sample = [usize::MAX; 2];
        let mut conflict = false;
        // Distances first: the unique rule needs to know which samples each slot matches.
        let dists = self.candidates(st, rev, &obs);
        // Samples each slot matches (within each sample's allowance), with the distance.
        let mut slot_matches: [Vec<(usize, u32)>; 2] = [Vec::new(), Vec::new()];
        for &(si, dist) in &dists {
            for k in 0..2 {
                if let Some(x) = dist[k].filter(|&x| x <= d.samples[si].mismatches) {
                    if strong(k, x) {
                        matched_on[k] = true;
                        matched_sample[k] = si;
                    }
                    slot_matches[k].push((si, x));
                }
            }
        }
        for &(si, dist) in &dists {
            let s = &d.samples[si];
            let ok = |k: usize| dist[k].is_some_and(|x| x <= s.mismatches);
            let has = |k: usize| s.index[k].is_some();
            let seen = |k: usize| dist[k].is_some();
            let firm = |k: usize| dist[k].is_some_and(|x| strong(k, x));
            let dual = has(0) && has(1);
            let unique = |missing: &mut bool| {
                // Indexes that match this sample decide; one that matches no sample at all
                // (sequencing errors) is ignored; one that matches another sample is a
                // conflict (on a dense slot only if exact).
                let other = |k: usize| {
                    slot_matches[k]
                        .iter()
                        .any(|&(x, dx)| x != si && strong(k, dx))
                };
                let good: Vec<usize> = (0..2).filter(|&k| has(k) && ok(k)).collect();
                let all_good = (0..2).all(|k| !has(k) || ok(k));
                let alone = good.iter().any(|&k| s.alone_on[k]);
                let vetoed = (0..2).any(|k| has(k) && seen(k) && !ok(k) && other(k));
                // A call resting on one of two indexes needs it exact on a dense slot (the
                // other index failing is a hint the read is junk). A sample with a single
                // index rests on it by design: its mismatches stand.
                // A weakly placed index (clipped first constant, no 5' side) needs every index
                // it rests on exact on a dense slot.
                let firm_enough = if weak {
                    good.iter().all(|&k| firm(k))
                } else {
                    !dual || good.len() >= 2 || good.iter().all(|&k| firm(k))
                };
                let pass = !good.is_empty() && !vetoed && (all_good || alone) && firm_enough;
                if !good.is_empty() && !pass && !vetoed {
                    *missing = true;
                }
                if !(0..2).any(|k| has(k) && seen(k)) {
                    *missing = true;
                }
                (pass, [has(0) && ok(0), has(1) && ok(1)])
            };
            let (pass, used) = match s.index_required {
                IndexRequired::I5 => (ok(0) && firm(0), [true, false]),
                IndexRequired::I7 => (ok(1) && firm(1), [false, true]),
                IndexRequired::All => {
                    let all_seen = (0..2).all(|k| !has(k) || seen(k));
                    let all_ok = (0..2).all(|k| !has(k) || ok(k));
                    if !all_seen && (0..2).all(|k| !seen(k) || ok(k)) {
                        missing = true;
                    }
                    (all_seen && all_ok, [has(0), has(1)])
                }
                IndexRequired::Unique => unique(&mut missing),
                IndexRequired::UniqueStrict => {
                    let any_seen = (0..2).any(|k| has(k) && seen(k));
                    let seen_ok = (0..2).all(|k| !(has(k) && seen(k)) || ok(k));
                    let all_seen = (0..2).all(|k| !has(k) || seen(k));
                    let alone = (0..2).any(|k| has(k) && seen(k) && s.alone_on[k]);
                    let n_seen = (0..2).filter(|&k| has(k) && seen(k)).count();
                    let all_firm = (0..2).all(|k| !(has(k) && seen(k)) || firm(k));
                    let firm_enough = if weak {
                        all_firm
                    } else {
                        !dual || n_seen >= 2 || all_firm
                    };
                    let pass = any_seen && seen_ok && (all_seen || alone) && firm_enough;
                    if any_seen && seen_ok && !pass {
                        missing = true;
                    }
                    if !any_seen {
                        missing = true;
                    }
                    (pass, [has(0) && seen(0), has(1) && seen(1)])
                }
            };
            if pass {
                let total: u32 = (0..2).filter(|&k| used[k]).filter_map(|k| dist[k]).sum();
                match best {
                    Some((b, _, _)) if total == b => tie = true,
                    Some((b, _, _)) if total > b => {}
                    _ => {
                        best = Some((total, si, used));
                        tie = false;
                    }
                }
            }
        }
        if matched_on[0] && matched_on[1] && matched_sample[0] != matched_sample[1] {
            conflict = true;
        }
        match best {
            Some(_) if tie => (Reason::IndexAmbiguous, None, 0, [false; 2]),
            Some((dist, si, used)) => (Reason::Assigned, Some(si), dist, used),
            None if conflict => (Reason::IndexConflict, None, 0, [false; 2]),
            None if missing => (Reason::IndexMissing, None, 0, [false; 2]),
            None => (Reason::NoIndexMatch, None, 0, [false; 2]),
        }
    }

    /// Every (structure, reversed?, 5' parse) whose 5' side fits with the fewest edits.
    fn locate(&self, read: &[u8]) -> Vec<(usize, bool, Five)> {
        let d = &self.design;
        let mut cands: Vec<(usize, bool, Five)> = Vec::new();
        for (i, s) in d.structures.iter().enumerate() {
            if let Some(f) = parse_five(&s.template, read) {
                cands.push((i, false, f));
            }
            if let Some(r) = &s.reverse
                && let Some(f) = parse_five(r, read)
            {
                cands.push((i, true, f));
            }
        }
        if let Some(min_edits) = cands.iter().map(|c| c.2.edits).min() {
            cands.retain(|c| c.2.edits == min_edits);
        }
        cands
    }

    /// Classify one read (bases as ASCII).
    pub fn classify(&self, read: &[u8]) -> Call {
        let d = &self.design;
        let none = Call {
            reason: Reason::NoStructure,
            structure: None,
            sample: None,
            full: false,
            insert: 0..read.len(),
            lead: 0,
            idx: [None, None],
            dist: 0,
            used: [false; 2],
            alt: None,
            reverse: false,
            one_landmark: false,
            clipped: false,
            five_missing: false,
            end_anchored: false,
            open: false,
        };
        let cands = self.locate(read);
        if cands.is_empty() {
            return self.no_five(read, none);
        }
        let mut calls: Vec<Call> = cands
            .into_iter()
            .map(|(st, rev, five)| {
                let s = &d.structures[st];
                let t = if rev {
                    s.reverse.as_ref().unwrap()
                } else {
                    &s.template
                };
                let three = parse_three(t, read, five.insert_start, s.min_adapter_overlap);
                let idx = [
                    five.idx[0].clone().or(three.idx[0].clone()),
                    five.idx[1].clone().or(three.idx[1].clone()),
                ];
                let (reason, sample, dist, used) = self.assign(st, rev, read, &idx, five.clipped);
                Call {
                    reason,
                    structure: Some(st),
                    sample,
                    full: three.full,
                    insert: five.insert_start..three.insert_end.max(five.insert_start),
                    lead: five.lead,
                    idx,
                    dist,
                    used,
                    // Reversed: the forward 3' adapter is the last constant before the insert.
                    alt: if rev { five.last_alt } else { three.alt },
                    reverse: rev,
                    one_landmark: five.one_landmark,
                    clipped: five.clipped,
                    five_missing: false,
                    end_anchored: three.end_anchored,
                    open: three.open,
                }
            })
            .collect();
        if calls.len() == 1 {
            return calls.pop().unwrap();
        }
        let assigned: Vec<usize> = (0..calls.len())
            .filter(|&i| calls[i].reason == Reason::Assigned)
            .collect();
        if assigned.len() == 1 {
            return calls.swap_remove(assigned[0]);
        }
        Call {
            reason: Reason::AmbiguousStructure,
            ..none
        }
    }

    /// A read with no 5' side. It may start inside the insert: then the 3' adapter places the
    /// index after it, which assigns the read (`rescue_3p`) when it names one sample.
    /// Otherwise say why nothing was found.
    fn no_five(&self, read: &[u8], none: Call) -> Call {
        let d = &self.design;
        let mut three_seen = false;
        let mut calls: Vec<Call> = Vec::new();
        for (st, s) in d.structures.iter().enumerate() {
            let fwd = std::iter::once((false, &s.template));
            for (rev, t) in fwd.chain(s.reverse.as_ref().map(|r| (true, r))) {
                if t.three.is_empty() {
                    continue;
                }
                let th = parse_three(t, read, 0, s.min_adapter_overlap);
                if !th.full || th.tail_only {
                    continue; // no 3' adapter (or only a prefix of it at the very end)
                }
                three_seen = true;
                if !s.rescue_3p || !t.has_three_index() {
                    continue;
                }
                // Only an index read in full can assign: the window between the constants
                // around it may be a few bases off its length (SBX insertions, deletions).
                let lens: Vec<(usize, usize)> = t
                    .three
                    .iter()
                    .filter_map(|e| match e {
                        Element::Index { slot, len } => Some((slot_ix(*slot), *len)),
                        _ => None,
                    })
                    .collect();
                let mut idx: [Option<Range<usize>>; 2] = [None, None];
                for (k, n) in lens {
                    idx[k] = th.idx[k]
                        .clone()
                        .filter(|r| r.len().abs_diff(n) <= SLACK && r.end <= read.len());
                }
                if idx.iter().all(|x| x.is_none()) {
                    continue;
                }
                let (reason, sample, dist, used) = self.assign(st, rev, read, &idx, true);
                if reason == Reason::Assigned {
                    calls.push(Call {
                        reason,
                        structure: Some(st),
                        sample,
                        full: true,
                        insert: 0..th.insert_end,
                        lead: 0,
                        idx,
                        dist,
                        used,
                        alt: if rev { None } else { th.alt },
                        reverse: rev,
                        one_landmark: false,
                        clipped: false,
                        five_missing: true,
                        end_anchored: th.end_anchored,
                        open: false,
                    });
                }
            }
        }
        if calls.len() == 1 {
            return calls.pop().unwrap();
        }
        let reason = if calls.len() > 1 {
            Reason::AmbiguousStructure
        } else if self.ends_in_five(read) {
            Reason::EndsIn5p
        } else if three_seen {
            Reason::StartsInInsert
        } else if low_complexity(read) {
            Reason::LowComplexity
        } else {
            Reason::NoStructure
        };
        Call { reason, ..none }
    }

    /// Some structure's first 5' constant is at the read start, and the read ends before
    /// the rest of the 5' side could.
    fn ends_in_five(&self, read: &[u8]) -> bool {
        self.design.structures.iter().any(|s| {
            let t = &s.template;
            let (_, lead_max) = t.lead().unwrap_or((0, 0));
            let mut els = t.five.iter().filter(|e| !matches!(e, Element::Lead { .. }));
            let Some(Element::Fixed { alts, .. }) = els.next() else {
                return false;
            };
            let rest: usize = els
                .map(|e| match e {
                    Element::Fixed { alts, .. } => {
                        alts.iter().map(|a| a.pattern.len()).min().unwrap_or(0)
                    }
                    Element::Index { len, .. } => *len,
                    _ => 0,
                })
                .sum();
            let (m, k) = (alt_len(alts), alt_k(alts));
            let end = find_alts(alts, read, 0, lead_max + m + k + SLACK)
                .map(|(h, _)| h.end)
                .or_else(|| clip_alts(alts, read).map(|c| c.0));
            end.is_some_and(|e| read.len() < e + rest + MIN_INSERT)
        })
    }

    /// For each auto-orientation (project, slot), count reads in which some sample of the
    /// project has its index as written / reverse-complemented within the project's
    /// mismatches. Indexes are compared in the forward template's orientation.
    pub fn orientation_votes(&self, reads: &[Vec<u8>]) -> Vec<OrientationVote> {
        let d = &self.design;
        let slots = d.auto_slots();
        let pats: Vec<Vec<(Pattern, Pattern)>> = slots
            .iter()
            .map(|&(p, slot)| {
                let k = slot_ix(slot);
                d.samples
                    .iter()
                    .filter(|s| s.project == p)
                    .filter_map(|s| s.sheet_index[k].as_ref())
                    .map(|x| {
                        let x = x.to_ascii_uppercase().into_bytes();
                        (Pattern::new(&x), Pattern::new(&revcomp(&x)))
                    })
                    .collect()
            })
            .collect();
        let mut votes: Vec<OrientationVote> = slots
            .iter()
            .map(|&(project, slot)| OrientationVote {
                project,
                slot,
                reads: 0,
                as_written: 0,
                revcomp: 0,
                fallback: false,
            })
            .collect();
        let mut window = Vec::new();
        for read in reads {
            for (st, rev, five) in self.locate(read) {
                let s = &d.structures[st];
                let t = if rev {
                    s.reverse.as_ref().unwrap()
                } else {
                    &s.template
                };
                let three = parse_three(t, read, five.insert_start, s.min_adapter_overlap);
                for (n, &(p, slot)) in slots.iter().enumerate() {
                    if d.projects[p].structure != st {
                        continue;
                    }
                    let k = slot_ix(slot);
                    let Some(r) = five.idx[k].clone().or(three.idx[k].clone()) else {
                        continue;
                    };
                    let w = &read[r.start.saturating_sub(INDEX_WIDEN)
                        ..(r.end + INDEX_WIDEN).min(read.len())];
                    window.clear();
                    if rev {
                        window.extend(revcomp(w));
                    } else {
                        window.extend_from_slice(w);
                    }
                    let mm = d.projects[p].mismatches;
                    let v = &mut votes[n];
                    v.reads += 1;
                    v.as_written += pats[n].iter().any(|x| x.0.best(&window) <= mm) as u64;
                    v.revcomp += pats[n].iter().any(|x| x.1.best(&window) <= mm) as u64;
                }
            }
        }
        votes
    }

    /// Output bins: 0 = Undetermined, then each sample's main bin, then partial bins.
    pub fn bins(&self) -> Vec<Bin> {
        let mut v = vec![Bin {
            sample: None,
            partial: false,
        }];
        for i in 0..self.design.samples.len() {
            v.push(Bin {
                sample: Some(i),
                partial: false,
            });
        }
        for (i, s) in self.design.samples.iter().enumerate() {
            if s.partial_reads == PartialReads::Separate {
                v.push(Bin {
                    sample: Some(i),
                    partial: true,
                });
            }
        }
        v
    }
}

#[derive(Debug, Clone, Copy)]
pub struct Bin {
    pub sample: Option<usize>,
    pub partial: bool,
}

/// Bases of insert below which a read with its 5' adapters is said to end in them.
const MIN_INSERT: usize = 10;

/// Homopolymer of 15+, one base 60%+ of the read, or two bases (A+T, C+G) 90%+.
fn low_complexity(read: &[u8]) -> bool {
    if read.is_empty() {
        return true;
    }
    let mut n = [0usize; 5];
    let (mut run, mut longest, mut prev) = (0usize, 0usize, 0u8);
    for &b in read {
        let b = b.to_ascii_uppercase();
        n[match b {
            b'A' => 0,
            b'C' => 1,
            b'G' => 2,
            b'T' => 3,
            _ => 4,
        }] += 1;
        run = if b == prev { run + 1 } else { 1 };
        prev = b;
        longest = longest.max(run);
    }
    let len = read.len();
    longest >= 15
        || n[..4].iter().any(|&x| x * 10 >= len * 6)
        || (n[0] + n[3]) * 10 >= len * 9
        || (n[1] + n[2]) * 10 >= len * 9
}

/// Longest lead length tracked separately in the histogram (longer ones share the last bin).
pub const LEAD_BINS: usize = 16;

#[derive(Debug, Clone, Default)]
pub struct SampleStats {
    pub reads: u64,
    pub full: u64,
    pub partial: u64,
    /// Template with nothing after the insert: neither full nor partial.
    pub open: u64,
    pub written: u64,
    pub written_bases: u64,
    pub too_short: u64,
    pub partial_not_written: u64,
    pub perfect: u64,
    pub one_mismatch: u64,
    pub two_plus: u64,
    pub by_all: u64,
    pub by_i5_only: u64,
    pub by_i7_only: u64,
    /// Full reads whose 3' adapter is the one the sample declares / another / unknown.
    pub adapter_expected: u64,
    pub adapter_other: u64,
    pub insert_bases: u64,
    /// Reads that matched the reversed template.
    pub reverse: u64,
    /// Reads that start inside the first 5' constant.
    pub clipped: u64,
    /// Reads with no 5' side, assigned by the index after the 3' adapter.
    pub five_missing: u64,
    /// Full reads whose 3' adapter ends the read with more edits than along the insert.
    pub end_anchored: u64,
}

#[derive(Debug, Clone, Default)]
pub struct StructureStats {
    /// Reads whose best structure this is (assigned or not).
    pub reads: u64,
    pub assigned: u64,
    pub full: u64,
    pub partial: u64,
    pub open: u64,
    pub reverse: u64,
    pub lead: [u64; LEAD_BINS + 1],
}

/// 1 bp read-length histograms; index 0 = partial, 1 = full.
#[derive(Debug, Clone, Default)]
pub struct LenHist {
    /// Length as sequenced.
    pub raw: [Vec<u64>; 3],
    /// Insert length (what is written when trimming).
    pub trimmed: [Vec<u64>; 3],
}

fn bump(v: &mut Vec<u64>, len: usize) {
    if v.len() <= len {
        v.resize(len + 1, 0);
    }
    v[len] += 1;
}

fn add_into(a: &mut Vec<u64>, b: &[u64]) {
    if a.len() < b.len() {
        a.resize(b.len(), 0);
    }
    for (x, y) in a.iter_mut().zip(b) {
        *x += y;
    }
}

#[derive(Debug, Clone, Default)]
pub struct DemuxStats {
    pub samples: Vec<SampleStats>,
    /// One per sample, then one for Undetermined (raw only, in `raw[0]`).
    pub lengths: Vec<LenHist>,
    pub structures: Vec<StructureStats>,
    pub reasons: [u64; REASONS.len()],
    pub undetermined_written: u64,
    pub undetermined_too_short: u64,
}

impl DemuxStats {
    pub fn new(d: &Design) -> Self {
        DemuxStats {
            samples: vec![SampleStats::default(); d.samples.len()],
            lengths: vec![LenHist::default(); d.samples.len() + 1],
            structures: vec![StructureStats::default(); d.structures.len()],
            ..Default::default()
        }
    }

    pub fn merge(&mut self, o: &DemuxStats) {
        for (a, b) in self.samples.iter_mut().zip(&o.samples) {
            a.reads += b.reads;
            a.full += b.full;
            a.partial += b.partial;
            a.open += b.open;
            a.written += b.written;
            a.written_bases += b.written_bases;
            a.too_short += b.too_short;
            a.partial_not_written += b.partial_not_written;
            a.perfect += b.perfect;
            a.one_mismatch += b.one_mismatch;
            a.two_plus += b.two_plus;
            a.by_all += b.by_all;
            a.by_i5_only += b.by_i5_only;
            a.by_i7_only += b.by_i7_only;
            a.adapter_expected += b.adapter_expected;
            a.adapter_other += b.adapter_other;
            a.insert_bases += b.insert_bases;
            a.reverse += b.reverse;
            a.clipped += b.clipped;
            a.five_missing += b.five_missing;
            a.end_anchored += b.end_anchored;
        }
        for (a, b) in self.structures.iter_mut().zip(&o.structures) {
            a.reads += b.reads;
            a.assigned += b.assigned;
            a.full += b.full;
            a.partial += b.partial;
            a.open += b.open;
            a.reverse += b.reverse;
            for (x, y) in a.lead.iter_mut().zip(&b.lead) {
                *x += y;
            }
        }
        for (a, b) in self.lengths.iter_mut().zip(&o.lengths) {
            for k in 0..3 {
                add_into(&mut a.raw[k], &b.raw[k]);
                add_into(&mut a.trimmed[k], &b.trimmed[k]);
            }
        }
        for (a, b) in self.reasons.iter_mut().zip(&o.reasons) {
            *a += b;
        }
        self.undetermined_written += o.undetermined_written;
        self.undetermined_too_short += o.undetermined_too_short;
    }

    /// Count a call (not the writing: see the worker). `read_len` is the untrimmed length.
    pub fn count(&mut self, d: &Design, c: &Call, read_len: usize) {
        match c.sample {
            Some(si) => {
                let h = &mut self.lengths[si];
                bump(&mut h.raw[c.class()], read_len);
                bump(&mut h.trimmed[c.class()], c.insert.len());
            }
            None => bump(&mut self.lengths[d.samples.len()].raw[0], read_len),
        }
        let ri = REASONS.iter().position(|r| *r == c.reason).unwrap();
        self.reasons[ri] += 1;
        if let Some(st) = c.structure {
            let s = &mut self.structures[st];
            s.reads += 1;
            match c.class() {
                1 => s.full += 1,
                2 => s.open += 1,
                _ => s.partial += 1,
            }
            s.lead[c.lead.min(LEAD_BINS)] += 1;
            s.reverse += c.reverse as u64;
        }
        if let Some(si) = c.sample {
            if let Some(st) = c.structure {
                self.structures[st].assigned += 1;
            }
            let s = &mut self.samples[si];
            s.reads += 1;
            match c.class() {
                1 => s.full += 1,
                2 => s.open += 1,
                _ => s.partial += 1,
            }
            match c.dist {
                0 => s.perfect += 1,
                1 => s.one_mismatch += 1,
                _ => s.two_plus += 1,
            }
            let defined = [
                d.samples[si].index[0].is_some(),
                d.samples[si].index[1].is_some(),
            ];
            if c.used == defined {
                s.by_all += 1;
            } else if c.used[0] {
                s.by_i5_only += 1;
            } else {
                s.by_i7_only += 1;
            }
            if c.full
                && let (Some(want), Some(alt), Some(Element::Fixed { alts, .. })) =
                    (&d.samples[si].adapter_3p, c.alt, {
                        let t = &d.structures[c.structure.unwrap()].template;
                        t.three_anchor().map(|(p, _)| &t.three[p])
                    })
            {
                if alts[alt as usize].name == *want {
                    s.adapter_expected += 1;
                } else {
                    s.adapter_other += 1;
                }
            }
            s.insert_bases += c.insert.len() as u64;
            s.reverse += c.reverse as u64;
            s.clipped += c.clipped as u64;
            s.five_missing += c.five_missing as u64;
            s.end_anchored += c.end_anchored as u64;
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::path::Path;

    fn design() -> Design {
        Design::load(
            &Path::new(env!("CARGO_MANIFEST_DIR"))
                .join("docs/examples/20261123_SEQ1022_Q1_R3.rdb-convert.toml"),
        )
        .unwrap()
    }

    const P5: &str = "AATGATACGGCGACCACCGAGATCTACAC";
    const R1: &str = "ACACTCTTTCCCTACACGACGCTCTTCCGATCT";
    const SRNA: &str = "TGGAATTCTCGGGTGCCAAGGAACTCCAGTCAC";
    const TS2: &str = "AGATCGGAAGAGCACACGTCTGAACTCCAGTCAC";
    const P7RC: &str = "ATCTCGTATGCCGTCTTCTGCTTG";
    const LIU1: &str = "CGCGTATCCCTTGGAGAACCACCTTGTTGG";
    const INSERT: &str = "GATTACAGATTACAGATTACACCCGGGTTTAAACCCGGGTTTAAAGGG";

    #[test]
    fn full_gex_read() {
        let dm = Demuxer::new(design());
        // GEX: i5 sheet AACGATAACA -> read TGTTATCGTT; i7 GTCACGGGTG as written.
        let read = format!("CAACAA{P5}TGTTATCGTT{R1}{INSERT}{SRNA}GTCACGGGTG{P7RC}");
        let c = dm.classify(read.as_bytes());
        assert_eq!(c.reason, Reason::Assigned);
        assert_eq!(dm.design.samples[c.sample.unwrap()].id, "ABLG01_GEX");
        assert!(c.full);
        assert_eq!(&read[c.insert.clone()], INSERT);
        assert_eq!(c.lead, 6);
        assert_eq!(c.used, [true, true]);
        assert_eq!(c.dist, 0);
    }

    /// `[keep:i5:N]` and `{keep:NAME}`: an amplicon's primers or an oligo's own end are found
    /// (identify the read, make it full) but stay in the insert. With nothing after the
    /// insert the read is open: neither full nor partial.
    #[test]
    fn kept_primers_and_terminal_sequences_stay_in_the_insert() {
        let mut c = crate::template::builtin_constants();
        c.insert("Runway".into(), "CAACAAT".into());
        c.insert("End".into(), "GCGATAAAACTC".into());
        let rates = crate::template::ErrorRates::default();
        let t = Template::parse(
            "[lead:0-10] {Runway} [keep:i5:12] [ins] {keep:End}?",
            &c,
            rates,
        )
        .unwrap();
        let (primer, body, end) = ("ACGTTGCAAGCT", "TTGGCCAATTGGCCAAGGTTACCAGT", "GCGATAAAACTC");
        let read = format!("CAACAAT{primer}{body}{end}");
        let f = parse_five(&t, read.as_bytes()).unwrap();
        assert_eq!(f.idx[0], Some(7..19));
        let th = parse_three(&t, read.as_bytes(), f.insert_start, 6);
        assert!(th.full && !th.open);
        assert_eq!(
            &read[f.insert_start..th.insert_end],
            format!("{primer}{body}{end}")
        );
        // Three errors in the 12-base end (over the 15% for adapters): still full, nothing cut.
        let damaged = format!("CAACAAT{primer}{body}GCcATAtAAgTC");
        let th = parse_three(&t, damaged.as_bytes(), f.insert_start, 6);
        assert!(th.full && th.end_anchored && th.insert_end == damaged.len());
        // The read runs on into another molecule: full, cut right after the end.
        let more = format!("{read}ATCAACAATTGACTACGCGT");
        let th = parse_three(&t, more.as_bytes(), f.insert_start, 6);
        assert!(th.full && th.insert_end == read.len());
        // A damaged end inside the read is not trusted as a cut: partial, uncut.
        let more = format!("{damaged}ATCAACAATTGACTACGCGT");
        let th = parse_three(&t, more.as_bytes(), f.insert_start, 6);
        assert!(!th.full && th.insert_end == more.len());
        // Only part of the end seen: the insert was not seen whole.
        let short = &read[..read.len() - 5];
        let th = parse_three(&t, short.as_bytes(), f.insert_start, 6);
        assert!(!th.full && !th.open && th.insert_end == short.len());
        // Nothing after the insert: open.
        let t = Template::parse("{Runway} [i5:12] [ins]", &c, rates).unwrap();
        let th = parse_three(&t, read.as_bytes(), 19, 6);
        assert!(th.open && !th.full && th.insert_end == read.len());
        // keep: only right before [ins] (an index) or as the only element after it.
        assert!(Template::parse("{keep:Runway} [i5:12] [ins]", &c, rates).is_err());
        assert!(Template::parse("{Runway} [i5:12] [ins] {keep:End} {P7rc}", &c, rates).is_err());
        assert!(
            Template::parse("{Runway} [i5:12] [ins] {keep:End}", &c, rates)
                .unwrap()
                .reversed()
                .is_err()
        );
    }

    /// A 3' adapter ending the read may carry more edits (END_RATE_3P) than one followed by
    /// more of the read (error_rate_3p), so damaged ends still make full reads without a
    /// looser search cutting inserts at chance matches.
    #[test]
    fn adapter_ending_the_read_takes_more_edits() {
        let dm = Demuxer::new(design());
        // Six substitutions in the 33-base adapter: over 15% (4), within 30% (9).
        let mut bad = SRNA.as_bytes().to_vec();
        for i in [2, 7, 12, 17, 22, 27] {
            bad[i] = if bad[i] == b'A' { b'C' } else { b'A' };
        }
        let bad = String::from_utf8(bad).unwrap();
        let read = format!("CAACAA{P5}TGTTATCGTT{R1}{INSERT}{bad}");
        let c = dm.classify(read.as_bytes());
        assert_eq!(c.reason, Reason::Assigned);
        assert!(c.full && c.end_anchored);
        assert_eq!(&read[c.insert.clone()], INSERT);
        // The same adapter with more read after it: not accepted, the read is partial.
        let read = format!("{read}CCTTAGGACTTGACCAGTTCAGGTACAAGT");
        let c = dm.classify(read.as_bytes());
        assert!(!c.full && !c.end_anchored);
    }

    /// On a dense index slot a call resting on one index needs it exact; both indexes
    /// agreeing may each carry an edit. Not dense: one edit alone is enough.
    #[test]
    fn dense_slots_need_exact_single_index_calls() {
        let text = |limit: &str| {
            std::fs::read_to_string(
                Path::new(env!("CARGO_MANIFEST_DIR"))
                    .join("docs/examples/20261123_SEQ1022_Q1_R3.rdb-convert.toml"),
            )
            .unwrap()
            .replace("[run]\n", &format!("[run]\nmax_index_chance = {limit}\n"))
        };
        let load =
            |limit: &str| Demuxer::new(Design::parse(&text(limit), Path::new("r3.toml")).unwrap());
        let (dense, loose) = (load("0.0"), load("1.0"));
        assert!(dense.fast.iter().all(|f| {
            f.dense
                .iter()
                .zip(&f.chance)
                .all(|(d, c)| *d == c.is_some_and(|c| c > 0.0))
        }));
        assert!(loose.fast.iter().all(|f| f.dense == [false, false]));
        // GDO partial read, i5 only, one substitution (GACTGTCAAT -> GACTGTGAAT).
        let read = format!("AACAA{P5}GACTGTGAAT{R1}{INSERT}");
        assert_eq!(loose.classify(read.as_bytes()).reason, Reason::Assigned);
        assert_eq!(dense.classify(read.as_bytes()).reason, Reason::IndexMissing);
        // Exact: assigned either way.
        let read = format!("AACAA{P5}GACTGTCAAT{R1}{INSERT}");
        assert_eq!(dense.classify(read.as_bytes()).reason, Reason::Assigned);
        // Full GEX read, one edit in each index: the two agree, assigned either way.
        let read = format!("CAACAA{P5}TGTTATGGTT{R1}{INSERT}{SRNA}GTCACGCGTG{P7RC}");
        let c = dense.classify(read.as_bytes());
        assert_eq!(c.reason, Reason::Assigned);
        assert_eq!((c.used, c.dist), ([true, true], 2));
    }

    #[test]
    fn partial_read_assigned_from_i5() {
        let dm = Demuxer::new(design());
        let read = format!("AACAA{P5}ATTGACAGTC{R1}{INSERT}");
        // GDO i5 sheet ATTGACAGTC -> read GACTGTCAAT; this read carries the sheet form: no match
        let c = dm.classify(read.as_bytes());
        assert_eq!(c.reason, Reason::NoIndexMatch);
        let read = format!("AACAA{P5}GACTGTCAAT{R1}{INSERT}");
        let c = dm.classify(read.as_bytes());
        assert_eq!(c.reason, Reason::Assigned);
        assert_eq!(dm.design.samples[c.sample.unwrap()].id, "ABLG01_GDO");
        assert!(!c.full);
        assert_eq!(c.used, [true, false]);
        assert_eq!(&read[c.insert.clone()], INSERT);
    }

    #[test]
    fn adapter_prefix_at_end_makes_it_full() {
        let dm = Demuxer::new(design());
        let read = format!("CAACAA{P5}GACTGTCAAT{R1}{INSERT}{}", &TS2[..8]);
        let c = dm.classify(read.as_bytes());
        assert!(c.full);
        assert_eq!(&read[c.insert.clone()], INSERT);
        let read = format!("CAACAA{P5}GACTGTCAAT{R1}{INSERT}{}", &TS2[..4]);
        let c = dm.classify(read.as_bytes());
        assert!(!c.full);
    }

    #[test]
    fn liu_with_indels_and_conflicts() {
        let dm = Demuxer::new(design());
        // RT_2 CTAGTACG, with one base deleted from P5 and one inserted in the index.
        let mut p5 = P5.to_string();
        p5.remove(12);
        let read = format!("AACAA{p5}CTAGGTACG{LIU1}{INSERT}");
        let c = dm.classify(read.as_bytes());
        assert_eq!(c.reason, Reason::Assigned);
        assert_eq!(
            dm.design.samples[c.sample.unwrap()].id,
            "DIPG7Zim3_inVTScreen_RT_2"
        );
        assert_eq!(c.dist, 1);
        // GEX i5 with GDO i7: conflict.
        let read = format!("CAACAA{P5}TGTTATCGTT{R1}{INSERT}{TS2}CACCGCACCA{P7RC}");
        assert_eq!(dm.classify(read.as_bytes()).reason, Reason::IndexConflict);
        // Junk.
        assert_eq!(dm.classify(INSERT.as_bytes()).reason, Reason::NoStructure);
    }

    fn r3_with(edit: impl Fn(String) -> String) -> Design {
        let p = Path::new(env!("CARGO_MANIFEST_DIR"))
            .join("docs/examples/20261123_SEQ1022_Q1_R3.rdb-convert.toml");
        let text = edit(std::fs::read_to_string(&p).unwrap());
        Design::parse(&text, &p).unwrap()
    }

    fn rc(s: &str) -> String {
        String::from_utf8(revcomp(s.as_bytes())).unwrap()
    }

    #[test]
    fn reads_from_the_p7_end() {
        let forward_only = Demuxer::new(design());
        let both = Demuxer::new(r3_with(|t| {
            t.replace(
                "[structures.TenX_Flex]\n",
                "[structures.TenX_Flex]\nstrands = \"both\"\n",
            )
        }));
        assert!(both.design.structures[0].reverse.is_some());
        // GEX molecule read from P7: P7, i7 (rc of GTCACGGGTG), rc(small RNA R2), rc(insert),
        // rc(R1), rc(i5 as in forward reads, TGTTATCGTT), rc(P5).
        let molecule = format!("{P5}TGTTATCGTT{R1}{INSERT}{SRNA}GTCACGGGTG{P7RC}");
        let read = format!("CAACAA{}", rc(&molecule));
        assert_eq!(
            forward_only.classify(read.as_bytes()).reason,
            Reason::NoStructure
        );
        let c = both.classify(read.as_bytes());
        assert_eq!(c.reason, Reason::Assigned);
        assert!(c.reverse && c.full);
        assert_eq!(both.design.samples[c.sample.unwrap()].id, "ABLG01_GEX");
        assert_eq!(&read[c.insert.clone()], rc(INSERT));
        assert_eq!(c.used, [true, true]);
        // The 3' adapter seen is reported against the forward alternatives (TenX_Flex lists
        // SmallRNA_R2 first).
        assert_eq!(c.alt, Some(0));
        // Partial from the P7 end: stops inside the insert; i7 alone identifies GEX.
        let read = format!("CAACAA{}", &rc(&molecule)[..120]);
        let c = both.classify(read.as_bytes());
        assert_eq!(c.reason, Reason::Assigned);
        assert!(c.reverse && !c.full);
        assert_eq!(c.used, [false, true]);
        // Forward reads are unaffected.
        let c = both.classify(format!("CAACAA{molecule}").as_bytes());
        assert!(!c.reverse && c.full);
    }

    /// Native SBX simplex layout: start adapter, sample id, insert, sample id, end adapter, with
    /// no constant between the ids and the insert. Sequences here are made up.
    #[test]
    fn index_right_after_the_insert() {
        let text = r#"
[run]
[constants]
Start = "GCTATGCGTACCAGTACTGCAGTC"
End = "CTGACGTAGCATCGGATCAGTCAG"
[structures.Native]
template = "[lead:0-10] {Start} [i5:12] [ins] [i7:12] {End}?"
strands = "both"
[projects.P]
structure = "Native"
samples = [
  { id = "A", i5 = "ACGTTGCAAGTC", i7 = "GATCCATGGTCA" },
  { id = "B", i5 = "TTGACCGTAGGA", i7 = "CAGTTCAGCTTG" },
]
"#;
        let dm = Demuxer::new(Design::parse(text, Path::new("native.toml")).unwrap());
        const START: &str = "GCTATGCGTACCAGTACTGCAGTC";
        const END: &str = "CTGACGTAGCATCGGATCAGTCAG";
        let molecule = format!("{START}ACGTTGCAAGTC{INSERT}GATCCATGGTCA{END}");
        let id = |c: &Call| dm.design.samples[c.sample.unwrap()].id.clone();
        // Full: both ids read, insert exact.
        let read = format!("CAACAA{molecule}");
        let c = dm.classify(read.as_bytes());
        assert_eq!((c.reason, c.full), (Reason::Assigned, true));
        assert_eq!(id(&c), "A");
        assert_eq!(c.used, [true, true]);
        assert_eq!(&read[c.insert.clone()], INSERT);
        // Only the start of the end adapter at the read end: still full, id placed back from it.
        let read = format!("CAACAA{START}ACGTTGCAAGTC{INSERT}GATCCATGGTCA{}", &END[..8]);
        let c = dm.classify(read.as_bytes());
        assert!(c.full && c.used == [true, true]);
        assert_eq!(&read[c.insert.clone()], INSERT);
        // Partial: stops in the insert, assigned on the first id.
        let read = format!("CAACAA{START}ACGTTGCAAGTC{}", &INSERT[..30]);
        let c = dm.classify(read.as_bytes());
        assert_eq!((c.reason, c.full), (Reason::Assigned, false));
        assert_eq!(c.used, [true, false]);
        // Read from the other end.
        let read = format!("CAACAA{}", rc(&molecule));
        let c = dm.classify(read.as_bytes());
        assert_eq!(
            (c.reason, c.full, c.reverse),
            (Reason::Assigned, true, true)
        );
        assert_eq!(id(&c), "A");
        assert_eq!(&read[c.insert.clone()], rc(INSERT));
        // Ids of two samples: conflict.
        let read = format!("CAACAA{START}ACGTTGCAAGTC{INSERT}CAGTTCAGCTTG{END}");
        assert_eq!(dm.classify(read.as_bytes()).reason, Reason::IndexConflict);
    }

    #[test]
    fn one_landmark_places_the_index() {
        let both = Demuxer::new(r3_with(|t| {
            t.replace(
                "[structures.TenX_Flex]\n",
                "[structures.TenX_Flex]\nstrands = \"both\"\n",
            )
        }));
        let molecule = format!("{P5}TGTTATCGTT{R1}{INSERT}{SRNA}GTCACGGGTG{P7RC}");
        let read = rc(&molecule);
        let (p7, rest) = read.split_at(P7RC.len());
        assert_eq!(p7, rc(P7RC));
        // P7 unrecognisable: i7 is placed back from the small RNA primer after it.
        let junk = "GTCAGTCAGTCAGTCAGTCAGTCAGTCAGTCAGTCA";
        let damaged = format!("CAACAA{}{rest}", &junk[..P7RC.len()]);
        let c = both.classify(damaged.as_bytes());
        assert_eq!(c.reason, Reason::Assigned);
        assert!(c.one_landmark && c.reverse && c.full);
        assert_eq!(both.design.samples[c.sample.unwrap()].id, "ABLG01_GEX");
        assert_eq!(&damaged[c.insert.clone()], rc(INSERT));
        // Primer after i7 unrecognisable: i7 is read after P7, the insert start inferred.
        let (head, tail) = rest.split_at(10 + SRNA.len());
        let damaged = format!("CAACAA{p7}{}{}{tail}", &head[..10], &junk[..SRNA.len()]);
        let c = both.classify(damaged.as_bytes());
        assert_eq!(c.reason, Reason::Assigned);
        assert!(c.one_landmark);
        assert_eq!(both.design.samples[c.sample.unwrap()].id, "ABLG01_GEX");
        assert_eq!(&damaged[c.insert.clone()], rc(INSERT));
        // Both gone: no structure.
        let damaged = format!(
            "CAACAA{}{}{}{tail}",
            &junk[..P7RC.len()],
            &head[..10],
            &junk[..SRNA.len()]
        );
        // Both gone: the 3' side (Read 1 primer, i5, P5 read backwards) still assigns it.
        let c = both.classify(damaged.as_bytes());
        assert_eq!(c.reason, Reason::Assigned);
        assert!(c.five_missing && c.reverse && c.full);
        assert_eq!(both.design.samples[c.sample.unwrap()].id, "ABLG01_GEX");
        assert!(damaged[c.insert.clone()].ends_with(rc(INSERT).as_str()));
        // ... unless rescue_3p is off: then the read starts in the insert, as far as can tell.
        let off = Demuxer::new(r3_with(|t| {
            t.replace(
                "[structures.TenX_Flex]\n",
                "[structures.TenX_Flex]\nstrands = \"both\"\nrescue_3p = false\n",
            )
        }));
        assert_eq!(
            off.classify(damaged.as_bytes()).reason,
            Reason::StartsInInsert
        );
        // Intact reads still use both landmarks.
        let c = both.classify(format!("CAACAA{read}").as_bytes());
        assert!(!c.one_landmark);
    }

    #[test]
    fn auto_orientation() {
        let d = r3_with(|t| {
            t.replace("i5_orientation = \"revcomp\"", "i5_orientation = \"auto\"")
                .replace(
                    "i5_orientation = \"as_written\"",
                    "i5_orientation = \"auto\"",
                )
        });
        assert!(d.unresolved);
        assert_eq!(d.auto_slots().len(), 2);
        // Reads as they really are: ABLG i5 reverse-complemented, Liu i5 as written.
        let mut reads = Vec::new();
        for _ in 0..150 {
            reads.push(format!("CAACAA{P5}TGTTATCGTT{R1}{INSERT}").into_bytes());
            reads.push(format!("CAACAA{P5}CTAGTACG{LIU1}{INSERT}").into_bytes());
        }
        let dm = Demuxer::with_auto_orientation(d.clone(), &reads).unwrap();
        assert!(!dm.design.unresolved);
        let o = |name: &str| {
            dm.design
                .projects
                .iter()
                .find(|p| p.name == name)
                .unwrap()
                .orientation[0]
        };
        assert_eq!(o("ABLG01"), Orientation::Revcomp);
        assert_eq!(o("V3-Liu-Lab"), Orientation::AsWritten);
        assert_eq!(
            dm.design.samples[0].index[0].as_deref(),
            Some(b"TGTTATCGTT".as_slice())
        );
        // Too few reads: as_written, flagged.
        let few = Demuxer::with_auto_orientation(d.clone(), &reads[..20]).unwrap();
        assert!(few.votes.iter().all(|v| v.fallback));
        // Plenty of reads both ways: refuse rather than guess.
        let mut mixed = reads.clone();
        for _ in 0..150 {
            mixed.push(format!("CAACAA{P5}AACGATAACA{R1}{INSERT}").into_bytes());
        }
        assert!(Demuxer::with_auto_orientation(d, &mixed).is_err());
    }

    fn eo_design() -> Design {
        let text = "[run]\n[constants]\nEO_runway = \"CAACAAGAGTCTTTT\"\nEnd = \"GCGATAAAACTC\"\n\
            [structures.EO]\ntemplate = \"[lead:0-10] {EO_runway} [i5:12] [ins] {End}?\"\n\
            [projects.P]\nstructure = \"EO\"\nindex_mismatches = 2\nsamples = [\n\
            { id = \"a\", i5 = \"AGCCTTCAATAG\" },\n{ id = \"b\", i5 = \"GGATGTTACTCC\" },\n]\n";
        Design::parse(text, Path::new("eo.toml")).unwrap()
    }

    #[test]
    fn read_starting_inside_the_first_constant() {
        let dm = Demuxer::new(eo_design());
        // Whole runway: not clipped.
        let read = format!("CAACAAGAGTCTTTTAGCCTTCAATAG{INSERT}GCGATAAAACTC");
        let c = dm.classify(read.as_bytes());
        assert_eq!(c.reason, Reason::Assigned);
        assert!(!c.clipped && c.full);
        // The read starts 8 bases into the runway (7 left).
        let read = format!("AGTCTTTTGGATGTTACTCC{INSERT}GCGATA");
        let c = dm.classify(read.as_bytes());
        assert_eq!(c.reason, Reason::Assigned);
        assert!(c.clipped && c.full);
        assert_eq!(dm.design.samples[c.sample.unwrap()].id, "b");
        assert_eq!(&read[c.insert.clone()], INSERT);
        // Under MIN_CLIP bases of runway left: no structure.
        let read = format!("TTTTGGATGTTACTCC{INSERT}");
        assert_ne!(dm.classify(read.as_bytes()).reason, Reason::Assigned);
    }

    #[test]
    fn read_without_a_five_prime_side_is_assigned_by_i7() {
        let dm = Demuxer::new(r3_with(|t| t));
        let read = format!("{INSERT}{SRNA}GTCACGGGTG{P7RC}");
        let c = dm.classify(read.as_bytes());
        assert_eq!(c.reason, Reason::Assigned);
        assert!(c.five_missing && c.full && !c.reverse);
        assert_eq!(dm.design.samples[c.sample.unwrap()].id, "ABLG01_GEX");
        assert_eq!(&read[c.insert.clone()], INSERT);
        assert_eq!(c.used, [false, true]);
        // i7 with a base lost, and with one gained: still assigned.
        for i7 in ["GTCACGGTG", "GTCACGGGTTG"] {
            let read = format!("{INSERT}{SRNA}{i7}{P7RC}");
            let c = dm.classify(read.as_bytes());
            assert_eq!(c.reason, Reason::Assigned, "{i7}");
            assert!(c.five_missing);
        }
        // The adapter without a readable i7 (read ends): not assigned.
        let read = format!("{INSERT}{SRNA}GTCA");
        assert_eq!(dm.classify(read.as_bytes()).reason, Reason::StartsInInsert);
    }
}
