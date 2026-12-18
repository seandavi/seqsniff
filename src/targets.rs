//! Amplicon target and region from where reads start on E. coli 16S (calibration E004).

use std::collections::HashMap;
use std::sync::OnceLock;

pub const K: usize = 11;
static ECOLI_FA: &str = include_str!("../reference/ecoli_16S.fa");

/// (strand, start window on E. coli 16S, regions consistent with a read starting there).
pub const REGION_STARTS: &[(char, i64, i64, &str)] = &[
    ('+', -150, 0, "full-length"),
    ('+', 1, 40, "V1-V2|V1-V3|full-length"),
    ('+', 330, 375, "V3-V4|V3-V5"),
    ('+', 505, 545, "V4|V4-V5"),
    ('+', 960, 1000, "V6-V8"),
    ('-', 330, 365, "V1-V2"),
    ('-', 510, 545, "V1-V3"),
    ('-', 770, 815, "V3-V4|V4"),
    ('-', 895, 935, "V4-V5|V3-V5"),
    ('-', 1380, 1415, "V6-V8|V9"),
    ('-', 1480, 1700, "full-length"),
];

pub fn primer_target(primer: &str) -> &'static str {
    match primer {
        "ITS1F" | "ITS1" | "ITS2" => "ITS1",
        "ITS3" | "fITS7" | "ITS4" => "ITS2",
        "TAReukF" | "TAReukR" => "18S V4",
        "1391F" | "EukBr" => "18S V9",
        _ => "",
    }
}

pub fn revcomp(s: &[u8]) -> Vec<u8> {
    s.iter()
        .rev()
        .map(|&b| match b {
            b'A' => b'T',
            b'C' => b'G',
            b'G' => b'C',
            b'T' => b'A',
            x => x,
        })
        .collect()
}

type Index = HashMap<Vec<u8>, Vec<(i64, char)>>;

fn index() -> &'static Index {
    static I: OnceLock<Index> = OnceLock::new();
    I.get_or_init(|| {
        let e: Vec<u8> = ECOLI_FA
            .lines()
            .skip(1)
            .flat_map(|l| l.trim().bytes())
            .map(|b| b.to_ascii_uppercase())
            .collect();
        let mut idx: Index = HashMap::new();
        for i in 0..=e.len() - K {
            let km = &e[i..i + K];
            idx.entry(km.to_vec())
                .or_default()
                .push((i as i64 + 1, '+'));
            idx.entry(revcomp(km))
                .or_default()
                .push((i as i64 + K as i64, '-'));
        }
        idx
    })
}

/// (strand, E. coli coordinate of the read's first base), by majority over k-mers in
/// 10-base bins; the position is the upper-median vote in the winning bin.
pub fn read_start(seq: &[u8]) -> Option<(char, i64)> {
    let idx = index();
    let window = if seq.len() > 600 { 200 } else { 70 };
    let end = window.min((seq.len() + 1).saturating_sub(K));
    // Insertion-ordered bins, so ties resolve as in the Python reference.
    let mut keys: Vec<(char, i64)> = Vec::new();
    let mut votes: HashMap<(char, i64), Vec<i64>> = HashMap::new();
    for i in 0..end {
        if let Some(hits) = idx.get(&seq[i..i + K]) {
            for &(pos, strand) in hits {
                let start = if strand == '+' {
                    pos - i as i64
                } else {
                    pos + i as i64
                };
                let key = (strand, start.div_euclid(10));
                votes.entry(key).or_insert_with(|| {
                    keys.push(key);
                    Vec::new()
                });
                votes.get_mut(&key).unwrap().push(start);
            }
        }
    }
    let mut best: Option<(char, i64)> = None;
    for k in &keys {
        if best.is_none_or(|b| votes[k].len() > votes[&b].len()) {
            best = Some(*k);
        }
    }
    let b = best?;
    let mut vs = votes[&b].clone();
    if vs.len() < 2 {
        return None;
    }
    vs.sort();
    Some((b.0, vs[vs.len() / 2]))
}

pub struct Region {
    pub mapped_frac: f64,
    pub start: Option<(char, i64)>,
    pub start_frac: f64,
    pub region: String,
}

/// Most common start (first seen wins ties), the share of reads within 5 bases of it, and
/// the regions it implies.
pub fn region(starts: &[Option<(char, i64)>]) -> Region {
    let n = starts.len().max(1) as f64;
    let mapped: Vec<(char, i64)> = starts.iter().flatten().copied().collect();
    let mut order: Vec<(char, i64)> = Vec::new();
    let mut counts: HashMap<(char, i64), usize> = HashMap::new();
    for s in &mapped {
        *counts.entry(*s).or_insert_with(|| {
            order.push(*s);
            0
        }) += 1;
    }
    let mut r = Region {
        mapped_frac: mapped.len() as f64 / n,
        start: None,
        start_frac: 0.0,
        region: String::new(),
    };
    let mut best: Option<(char, i64)> = None;
    for s in &order {
        if best.is_none_or(|b| counts[s] > counts[&b]) {
            best = Some(*s);
        }
    }
    if let Some((strand, pos)) = best {
        let near = mapped
            .iter()
            .filter(|(st, p)| *st == strand && (p - pos).abs() <= 5)
            .count();
        r.start = best;
        r.start_frac = near as f64 / n;
        r.region = REGION_STARTS
            .iter()
            .find(|(st, lo, hi, _)| *st == strand && *lo <= pos && pos <= *hi)
            .map(|x| x.3.to_string())
            .unwrap_or_default();
    }
    r
}

#[cfg(test)]
mod tests {
    use super::*;

    fn ecoli() -> Vec<u8> {
        ECOLI_FA
            .lines()
            .skip(1)
            .flat_map(|l| l.trim().bytes())
            .collect()
    }

    #[test]
    fn read_start_maps_both_strands() {
        let e = ecoli();
        assert_eq!(read_start(&e[514..664]), Some(('+', 515)));
        let mut s = b"NNNN".to_vec();
        s.extend_from_slice(&e[533..680]);
        assert_eq!(read_start(&s), Some(('+', 530)));
        assert_eq!(read_start(&revcomp(&e[655..806])), Some(('-', 806)));
    }

    #[test]
    fn v4_region() {
        let e = ecoli();
        let starts: Vec<_> = (0..50).map(|_| read_start(&e[533..683])).collect();
        let r = region(&starts);
        assert_eq!(r.region, "V4|V4-V5");
        assert_eq!(r.start_frac, 1.0);
    }
}
