//! Error-tolerant matching for read-structure elements.
//!
//! Fixed sequences (adapters, primers) are found with Myers' bit-parallel edit-distance scan
//! (patterns up to 64 bases): substitutions, insertions and deletions all count as one edit.
//! A forward scan gives where the best match ends; a backward scan anchored at that end gives
//! where it starts. Index sequences are compared with a small Levenshtein distance.

/// Base code: A, C, G, T, anything else.
#[inline]
fn code(b: u8) -> usize {
    match b {
        b'A' | b'a' => 0,
        b'C' | b'c' => 1,
        b'G' | b'g' => 2,
        b'T' | b't' => 3,
        _ => 4,
    }
}

/// A fixed sequence prepared for scanning, both forwards and reversed.
#[derive(Debug, Clone)]
pub struct Pattern {
    pub seq: Vec<u8>,
    fwd: [u64; 5],
    rev: [u64; 5],
    m: usize,
}

fn peq(seq: impl Iterator<Item = u8>) -> [u64; 5] {
    let mut p = [0u64; 5];
    for (i, b) in seq.enumerate() {
        let c = code(b);
        if c < 4 {
            p[c] |= 1 << i;
        }
    }
    p
}

/// Where a pattern matched: `text[start..end]`, with `edits` edits.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct Hit {
    pub start: usize,
    pub end: usize,
    pub edits: u32,
}

impl Pattern {
    pub fn new(seq: &[u8]) -> Self {
        assert!(!seq.is_empty() && seq.len() <= 64, "pattern length 1-64");
        Pattern {
            seq: seq.to_ascii_uppercase(),
            fwd: peq(seq.iter().copied()),
            rev: peq(seq.iter().rev().copied()),
            m: seq.len(),
        }
    }

    pub fn len(&self) -> usize {
        self.m
    }

    pub fn is_empty(&self) -> bool {
        self.m == 0
    }

    /// Myers scan. Calls `f(j, d)` after text position `j` with the edit distance `d` of the
    /// best alignment of the whole pattern ending there. `anchored`: the alignment must start
    /// at the first text position (otherwise it may start anywhere).
    #[inline]
    fn scan(
        peq: &[u64; 5],
        m: usize,
        text: impl Iterator<Item = u8>,
        anchored: bool,
        mut f: impl FnMut(usize, u32) -> bool,
    ) {
        let mask = if m == 64 { !0 } else { (1u64 << m) - 1 };
        let high = 1u64 << (m - 1);
        let mut pv = mask;
        let mut mv = 0u64;
        let mut score = m as u32;
        for (j, b) in text.enumerate() {
            let eq = peq[code(b)];
            let xv = eq | mv;
            let xh = (((eq & pv).wrapping_add(pv)) ^ pv) | eq;
            let mut ph = mv | !(xh | pv);
            let mut mh = pv & xh;
            if ph & high != 0 {
                score += 1;
            } else if mh & high != 0 {
                score -= 1;
            }
            ph <<= 1;
            mh <<= 1;
            if anchored {
                ph |= 1;
            }
            pv = (mh | !(xv | ph)) & mask;
            mv = ph & xv & mask;
            if !f(j, score) {
                return;
            }
        }
    }

    /// Leftmost match with at most `k` edits in `text`: from the first place the distance
    /// drops to `k` or below, the lowest distance within the following `k + 1` positions (an
    /// insertion in the read holds the distance level for a base before it falls again, so a
    /// plain local minimum would end the match early).
    pub fn find(&self, text: &[u8], k: u32) -> Option<Hit> {
        let mut best: Option<(usize, u32)> = None;
        let reach = k as usize + 1;
        Self::scan(
            &self.fwd,
            self.m,
            text.iter().copied(),
            false,
            |j, d| match best {
                None if d <= k => {
                    best = Some((j, d));
                    true
                }
                None => true,
                Some((_, bd)) if d < bd => {
                    best = Some((j, d));
                    d > 0
                }
                Some((bj, _)) => j - bj < reach,
            },
        );
        let (j, d) = best?;
        let end = j + 1;
        Some(Hit {
            start: self.start_of(text, end, d),
            end,
            edits: d,
        })
    }

    /// Start of the best alignment ending at `end` (backward scan anchored at `end`). Among
    /// equally good starts, the one giving a length closest to the pattern's.
    fn start_of(&self, text: &[u8], end: usize, d: u32) -> usize {
        let limit = (self.m + d as usize + 1).min(end);
        let mut best = (u32::MAX, usize::MAX, end);
        Self::scan(
            &self.rev,
            self.m,
            text[end - limit..end].iter().rev().copied(),
            true,
            |j, s| {
                let len = j + 1;
                let off = len.abs_diff(self.m);
                if (s, off) < (best.0, best.1) {
                    best = (s, off, end - len);
                }
                true
            },
        );
        best.2
    }

    /// The whole pattern ending within `slack` bases of the end of `text`, with at most `k`
    /// edits: the fewest edits, then the end closest to the text end.
    pub fn suffix_match(&self, text: &[u8], k: u32, slack: usize) -> Option<Hit> {
        let n = text.len();
        let from = n.saturating_sub(self.m + k as usize + slack);
        let mut best: Option<(u32, usize)> = None; // (edits, end)
        Self::scan(
            &self.fwd,
            self.m,
            text[from..].iter().copied(),
            false,
            |j, d| {
                let end = from + j + 1;
                if d <= k && end + slack >= n && best.is_none_or(|b| (d, n - end) < (b.0, n - b.1))
                {
                    best = Some((d, end));
                }
                true
            },
        );
        let (d, end) = best?;
        Some(Hit {
            start: self.start_of(text, end, d),
            end,
            edits: d,
        })
    }

    /// Smallest edit distance of the whole pattern against any part of `text`.
    pub fn best(&self, text: &[u8]) -> u32 {
        let mut best = self.m as u32;
        Self::scan(&self.fwd, self.m, text.iter().copied(), false, |_, d| {
            best = best.min(d);
            true
        });
        best
    }

    /// Longest prefix of the pattern, at least `min` bases long, that the text ends with,
    /// allowing one mismatch per 10 bases (none below 10). Returns the prefix length.
    /// The whole pattern aligned to the start of `text` (anchored there, free end) with at
    /// most `k` edits: (end in text, edits), the fewest edits and then the end closest to the
    /// pattern length.
    pub fn prefix_match(&self, text: &[u8], k: u32) -> Option<(usize, u32)> {
        let n = text.len().min(self.m + k as usize);
        let mut best: Option<(u32, usize, usize)> = None;
        Self::scan(
            &self.fwd,
            self.m,
            text[..n].iter().copied(),
            true,
            |j, d| {
                let len = j + 1;
                let key = (d, len.abs_diff(self.m));
                if d <= k && best.is_none_or(|b| key < (b.0, b.1)) {
                    best = Some((d, key.1, len));
                }
                true
            },
        );
        best.map(|(d, _, len)| (len, d))
    }

    pub fn end_overlap(&self, text: &[u8], min: usize) -> Option<usize> {
        let max = self.m.min(text.len());
        (min.max(1)..=max).rev().find(|&k| {
            let tail = &text[text.len() - k..];
            let mism = tail
                .iter()
                .zip(&self.seq)
                .filter(|(a, b)| !a.eq_ignore_ascii_case(b))
                .count();
            mism <= k / 10
        })
    }
}

/// Levenshtein distance, stopping early once it must exceed `cap` (then returns `cap + 1`).
pub fn edit_distance(a: &[u8], b: &[u8], cap: u32) -> u32 {
    if a.len().abs_diff(b.len()) as u32 > cap {
        return cap + 1;
    }
    let mut prev: Vec<u32> = (0..=b.len() as u32).collect();
    let mut cur = vec![0u32; b.len() + 1];
    for (i, &x) in a.iter().enumerate() {
        cur[0] = i as u32 + 1;
        let mut row_min = cur[0];
        for (j, &y) in b.iter().enumerate() {
            let sub = prev[j] + u32::from(!x.eq_ignore_ascii_case(&y));
            cur[j + 1] = sub.min(prev[j + 1] + 1).min(cur[j] + 1);
            row_min = row_min.min(cur[j + 1]);
        }
        if row_min > cap {
            return cap + 1;
        }
        std::mem::swap(&mut prev, &mut cur);
    }
    prev[b.len()].min(cap + 1)
}

pub fn revcomp(s: &[u8]) -> Vec<u8> {
    s.iter()
        .rev()
        .map(|b| match b.to_ascii_uppercase() {
            b'A' => b'T',
            b'C' => b'G',
            b'G' => b'C',
            b'T' => b'A',
            other => other,
        })
        .collect()
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn find_does_not_stop_at_a_plateau() {
        // Adapter with an extra base inserted 5 bases before its end, then the index.
        let p = Pattern::new(b"AGATCGGAAGAGCGTCGTGTAGGGAAAGAGTGT");
        let read = b"TTTTTTTTTTAGATCGGAAGAGCGTCGTGTAGGGAAAGAGGTGTAGCAGGACAG";
        let h = p.find(read, 5).unwrap();
        // Ending 2 bases early ties with the true end (both 1 edit); the index search widens
        // slots by 2 for exactly this. Stopping at the first end within 5 edits did not.
        assert_eq!(h.edits, 1);
        assert!((42..=44).contains(&h.end), "end {}", h.end);
    }

    const P5: &[u8] = b"AATGATACGGCGACCACCGAGATCTACAC";

    #[test]
    fn finds_exact_and_with_edits() {
        let p = Pattern::new(P5);
        let read = [b"CAACAA".as_slice(), P5, b"TCGCCTTACGCG"].concat();
        assert_eq!(
            p.find(&read, 3),
            Some(Hit {
                start: 6,
                end: 35,
                edits: 0
            })
        );
        // Deletion of one base (the T at pattern position 2) and a substitution.
        let mut damaged = P5.to_vec();
        damaged.remove(2);
        damaged[10] = b'T';
        let read = [b"AACAA".as_slice(), &damaged, b"TCGCCTTA"].concat();
        let h = p.find(&read, 3).unwrap();
        // "AA|AGATAC" fits P5's "AATGATAC" as a deletion (start 5) or a substitution
        // (start 4): equally good.
        assert_eq!((h.end, h.edits), (5 + 28, 2));
        assert!(h.start == 4 || h.start == 5);
        assert_eq!(p.find(b"ACGTACGTACGTACGTACGTACGTACGTACGTACGT", 3), None);
    }

    #[test]
    fn insertion_moves_the_end() {
        let p = Pattern::new(P5);
        let mut ins = P5.to_vec();
        ins.insert(15, b'G');
        let read = [b"CAACAA".as_slice(), &ins, b"TTTT"].concat();
        let h = p.find(&read, 3).unwrap();
        assert_eq!((h.start, h.end, h.edits), (6, 6 + 30, 1));
    }

    #[test]
    fn end_overlap_needs_min_length() {
        let p = Pattern::new(b"TGGAATTCTCGGGTGCCAAGGAACTCCAGTCAC");
        assert_eq!(p.end_overlap(b"ACGTACGTTGGAATT", 6), Some(7));
        assert_eq!(p.end_overlap(b"ACGTACGTTGGAA", 6), None);
        assert_eq!(p.end_overlap(b"ACGTACGTTGGAATTCTCGG", 6), Some(12));
        assert_eq!(p.end_overlap(b"ACGTACGTTGGAATTCTAGG", 6), Some(12));
    }

    #[test]
    fn levenshtein() {
        assert_eq!(edit_distance(b"TCGCCTTA", b"TCGCCTTA", 2), 0);
        assert_eq!(edit_distance(b"TCGCCTTA", b"TCGCTTA", 2), 1);
        assert_eq!(edit_distance(b"TCGCCTTA", b"AGCGTAGC", 2), 3);
        assert_eq!(revcomp(b"AACGATAACA"), b"TGTTATCGTT");
    }
}
