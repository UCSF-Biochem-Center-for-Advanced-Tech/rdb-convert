//! Index lookup that does not grow with the number of samples.
//!
//! The demultiplexer asks, for one index slot of a read, which samples' indexes lie within
//! their mismatch allowance of the observed window (the slot widened by a few bases), and at
//! what distance. The plain way runs a semi-global edit-distance search per sample. This module
//! precomputes, for every index of a structure, every string within `m` edits of it (its edit
//! ball, with the exact distance), in a hash table. A window is then answered by looking up
//! each of its substrings of length L-m..L+m: the semi-global distance of a pattern to a text
//! is the smallest edit distance to any substring, so the answer is exactly the same.
//!
//! Windows containing anything but A, C, G, T fall back to the plain search (an N would match
//! nothing here but counts as one substitution there). Tables that would be too large (many
//! samples with 2-3 mismatches allowed) are not built.

use std::collections::HashMap;
use std::hash::{BuildHasherDefault, Hasher};

/// Largest number of table entries (strings) built for one structure.
pub const MAX_ENTRIES: usize = 6_000_000;

/// Multiplicative hasher for the packed u64 keys.
#[derive(Default)]
pub struct KeyHasher(u64);

impl Hasher for KeyHasher {
    fn finish(&self) -> u64 {
        self.0
    }
    fn write(&mut self, _: &[u8]) {
        unreachable!("only u64 keys")
    }
    fn write_u64(&mut self, k: u64) {
        self.0 = (k ^ (k >> 29)).wrapping_mul(0x9E37_79B9_7F4A_7C15);
    }
}

type Map = HashMap<u64, (u32, u32), BuildHasherDefault<KeyHasher>>;

fn code(b: u8) -> Option<u64> {
    match b {
        b'A' => Some(0),
        b'C' => Some(1),
        b'G' => Some(2),
        b'T' => Some(3),
        _ => None,
    }
}

/// Length in the top 6 bits, then 2 bits per base (up to 29 bases).
fn pack(s: &[u8]) -> Option<u64> {
    if s.len() > 29 {
        return None;
    }
    let mut k = 0u64;
    for &b in s {
        k = (k << 2) | code(b)?;
    }
    Some(k | ((s.len() as u64) << 58))
}

/// Every string within `m` edits of `p`, with its edit distance (breadth-first over single
/// edits, so the level at which a string is first reached is its distance).
fn ball(p: &[u8], m: u32) -> Vec<(Vec<u8>, u8)> {
    let mut seen: HashMap<Vec<u8>, u8> = HashMap::new();
    seen.insert(p.to_vec(), 0);
    let mut frontier = vec![p.to_vec()];
    for level in 1..=m as u8 {
        let mut next = Vec::new();
        let mut add = |s: Vec<u8>, next: &mut Vec<Vec<u8>>| {
            if !seen.contains_key(&s) {
                seen.insert(s.clone(), level);
                next.push(s);
            }
        };
        for s in &frontier {
            for i in 0..s.len() {
                for &b in b"ACGT" {
                    if b != s[i] {
                        let mut t = s.clone();
                        t[i] = b;
                        add(t, &mut next);
                    }
                }
                let mut t = s.clone();
                t.remove(i);
                add(t, &mut next);
            }
            for i in 0..=s.len() {
                for &b in b"ACGT" {
                    let mut t = s.clone();
                    t.insert(i, b);
                    add(t, &mut next);
                }
            }
        }
        frontier = next;
    }
    seen.into_iter().filter(|(s, _)| !s.is_empty()).collect()
}

/// The edit balls of one slot's indexes (one structure, one read direction).
pub struct SlotTable {
    /// Largest allowance among the samples: the ball radius.
    pub m: u32,
    min_len: usize,
    max_len: usize,
    map: Map,
    /// (sample position in the structure, distance), grouped by map entry.
    entries: Vec<(u32, u8)>,
}

impl SlotTable {
    /// `indexes`: (sample position in the structure, index as it appears in reads, allowance).
    /// None if there is no index or the table would exceed `budget` entries.
    pub fn build(indexes: &[(usize, &[u8], u32)], budget: &mut usize) -> Option<SlotTable> {
        let m = indexes.iter().map(|x| x.2).max()?;
        if indexes
            .iter()
            .any(|x| x.1.len() + m as usize > 29 || pack(x.1).is_none())
        {
            return None;
        }
        let mut groups: HashMap<u64, Vec<(u32, u8)>> = HashMap::new();
        for &(n, seq, _) in indexes {
            for (s, d) in ball(seq, m) {
                if *budget == 0 {
                    return None;
                }
                *budget -= 1;
                groups.entry(pack(&s)?).or_default().push((n as u32, d));
            }
        }
        let mut map = Map::default();
        let mut entries = Vec::new();
        for (k, v) in groups {
            map.insert(k, (entries.len() as u32, v.len() as u32));
            entries.extend(v);
        }
        Some(SlotTable {
            m,
            min_len: indexes.iter().map(|x| x.1.len()).min()?,
            max_len: indexes.iter().map(|x| x.1.len()).max()?,
            map,
            entries,
        })
    }

    /// Samples within `m` edits of some substring of `window`, each with its smallest
    /// distance, sorted by sample position. None if the window has a base other than ACGT.
    pub fn lookup(&self, window: &[u8], out: &mut Vec<(u32, u8)>) -> Option<()> {
        out.clear();
        if window.iter().any(|&b| code(b).is_none()) {
            return None;
        }
        let m = self.m as usize;
        let lo = self.min_len.saturating_sub(m).max(1);
        let hi = (self.max_len + m).min(window.len());
        for len in lo..=hi {
            for start in 0..=window.len() - len {
                if let Some(&(a, n)) =
                    pack(&window[start..start + len]).and_then(|k| self.map.get(&k))
                {
                    out.extend_from_slice(&self.entries[a as usize..(a + n) as usize]);
                }
            }
        }
        out.sort_unstable();
        out.dedup_by_key(|x| x.0); // sorted by (sample, distance): keeps the smallest
        Some(())
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::align::Pattern;

    #[test]
    fn ball_sizes_and_distances() {
        let b = ball(b"ACGTACGTAC", 1);
        assert!(
            b.iter()
                .all(|(s, d)| crate::align::edit_distance(s, b"ACGTACGTAC", 3) == *d as u32)
        );
        assert_eq!(b.iter().filter(|x| x.1 == 0).count(), 1);
        assert!(b.len() > 60 && b.len() < 100);
    }

    /// Lookups agree with the semi-global search on random windows.
    #[test]
    fn lookup_matches_the_plain_search() {
        let mut x = 0x2545F4914F6CDD1Du64;
        let mut rnd = |n: usize| {
            (0..n)
                .map(|_| {
                    x ^= x << 13;
                    x ^= x >> 7;
                    x ^= x << 17;
                    b"ACGT"[(x % 4) as usize]
                })
                .collect::<Vec<u8>>()
        };
        for m in 0..=2u32 {
            let idx: Vec<Vec<u8>> = (0..40).map(|_| rnd(10)).collect();
            let list: Vec<(usize, &[u8], u32)> = idx
                .iter()
                .enumerate()
                .map(|(n, s)| (n, s.as_slice(), m))
                .collect();
            let mut budget = MAX_ENTRIES;
            let t = SlotTable::build(&list, &mut budget).unwrap();
            let pats: Vec<Pattern> = idx.iter().map(|s| Pattern::new(s)).collect();
            let mut out = Vec::new();
            for trial in 0..3000 {
                // Random windows, some planted with a mutated index, of varied length.
                let mut w = rnd(6 + trial % 12);
                if trial % 3 == 0 {
                    let p = &idx[trial % idx.len()];
                    let mut q = p.clone();
                    q[trial % 10] = b'A';
                    if trial % 2 == 0 {
                        q.remove(3);
                    }
                    w = [rnd(2), q, rnd(2)].concat();
                }
                t.lookup(&w, &mut out).unwrap();
                let want: Vec<(u32, u8)> = pats
                    .iter()
                    .enumerate()
                    .filter_map(|(n, p)| {
                        let d = p.best(&w);
                        (d <= m).then_some((n as u32, d as u8))
                    })
                    .collect();
                assert_eq!(out, want, "m={m} window {}", String::from_utf8_lossy(&w));
            }
        }
    }

    #[test]
    fn non_acgt_falls_back() {
        let list = [(0usize, &b"ACGTACGTAC"[..], 1u32)];
        let mut budget = MAX_ENTRIES;
        let t = SlotTable::build(&list, &mut budget).unwrap();
        let mut out = Vec::new();
        assert!(t.lookup(b"TTACGTNCGTACTT", &mut out).is_none());
    }
}
