//! Random-hexamer priming at read starts, the mark of cDNA (E030, E031).
//!
//! First-strand synthesis from random hexamers leaves a fixed base bias in the first dozen
//! read cycles, whatever the organism. Two measures of it must agree, because each alone is
//! fooled by some DNA kits: [`gc_delta`] by some Nanopore libraries, [`hexamer_score`] by some
//! enzymatic fragmentation. Both work on base counts by cycle (`signals::start_counts`). The
//! calibration's `priming.py` is the same computation, and `just parity` checks they agree.

#![allow(clippy::needless_range_loop)] // cycles and bases index several arrays at once

use std::sync::OnceLock;

/// Base counts (ACGT) for read cycles 1-30, then cycles 31-300 pooled.
pub type Counts = [[u64; 4]; 31];

/// Cycles in the start profile; cycle 1 is left out of the fit (end repair and ligation).
const PROFILE: usize = 13;
const DIM: usize = (PROFILE - 1) * 4;
/// Inserts needed for a profile.
const MIN_INSERTS: usize = 200;

/// Start profiles (log2 enrichment over the read body, cycles 2-13) of random-hexamer cDNA,
/// Tn5 tagmentation and enzymatic fragmentation: medians of public runs outside the benchmark.
fn signatures() -> &'static [[f64; DIM]; 3] {
    static S: OnceLock<[[f64; DIM]; 3]> = OnceLock::new();
    S.get_or_init(|| {
        let mut out = [[0.0; DIM]; 3];
        for line in include_str!("../reference/start_signatures.tsv")
            .lines()
            .skip(1)
        {
            let c: Vec<&str> = line.split('\t').collect();
            let which = ["hexamer", "tn5", "enzymatic"]
                .iter()
                .position(|n| *n == c[0])
                .expect("known signature");
            let cycle: usize = c[1].parse().expect("cycle");
            if (2..=PROFILE).contains(&cycle) {
                for b in 0..4 {
                    out[which][(cycle - 2) * 4 + b] = c[2 + b].parse().expect("value");
                }
            }
        }
        out
    })
}

/// GC in cycles 1-6 above the body (cycles 16-30), less any excess in cycles 7-12. Hexamers that
/// prime are GC-rich; the second window rules out a library that is merely GC-rich at its starts.
/// `counts` are over distinct inserts.
pub fn gc_delta(counts: &Counts) -> f64 {
    let gc = |c: &[u64; 4]| (c[1] + c[2]) as f64;
    let total = |c: &[u64; 4]| c.iter().sum::<u64>() as f64;
    let body: f64 = counts[15..30].iter().map(total).sum();
    if body == 0.0 {
        return 0.0;
    }
    let background = counts[15..30].iter().map(gc).sum::<f64>() / body;
    let excess = |from: usize| {
        counts[from..from + 6]
            .iter()
            .filter(|c| total(c) > 0.0)
            .map(|c| gc(c) / total(c) - background)
            .sum::<f64>()
    };
    (excess(0) - excess(6).max(0.0)) / 6.0
}

/// Weight of the hexamer signature in the run's start profile, fitted with the Tn5 and enzymatic
/// ones by least squares with no negative weights, times the share of the profile explained.
/// About 1 in a random-primed library, about 0 otherwise. `counts` are over inserts of 40+
/// bases, `inserts` their number.
pub fn hexamer_score(counts: &Counts, inserts: usize) -> f64 {
    if inserts < MIN_INSERTS {
        return 0.0;
    }
    let mut body = [0.0; 4];
    for c in &counts[20..] {
        for b in 0..4 {
            body[b] += c[b] as f64;
        }
    }
    let body_total = body.iter().sum::<f64>().max(1.0);
    let mut x = [0.0; DIM];
    for cycle in 1..PROFILE {
        let total = (counts[cycle].iter().sum::<u64>() as f64).max(1.0);
        for b in 0..4 {
            let start = counts[cycle][b] as f64 / total;
            x[(cycle - 1) * 4 + b] = ((start + 0.01) / (body[b] / body_total + 0.01)).log2();
        }
    }
    let dot = |a: &[f64; DIM], b: &[f64; DIM]| a.iter().zip(b).map(|(p, q)| p * q).sum::<f64>();
    let sig = signatures();
    let total = dot(&x, &x);
    if total == 0.0 {
        return 0.0;
    }
    // The best fit over every subset of signatures whose weights all come out non-negative.
    let (mut best, mut hexamer) = (total, 0.0);
    for subset in 1..8usize {
        let used: Vec<usize> = (0..3).filter(|i| subset >> i & 1 == 1).collect();
        let a = used
            .iter()
            .map(|&i| used.iter().map(|&j| dot(&sig[i], &sig[j])).collect())
            .collect();
        let Some(w) = solve(a, used.iter().map(|&i| dot(&sig[i], &x)).collect()) else {
            continue;
        };
        let residual = (0..DIM)
            .map(|d| {
                x[d] - used
                    .iter()
                    .zip(&w)
                    .map(|(&i, w)| w * sig[i][d])
                    .sum::<f64>()
            })
            .map(|r| r * r)
            .sum::<f64>();
        if w.iter().all(|&w| w >= 0.0) && residual < best {
            best = residual;
            hexamer = if used[0] == 0 { w[0] } else { 0.0 };
        }
    }
    hexamer * (1.0 - best / total)
}

/// Gaussian elimination with partial pivoting, for the 1-3 equations above.
fn solve(mut a: Vec<Vec<f64>>, mut y: Vec<f64>) -> Option<Vec<f64>> {
    let n = y.len();
    for i in 0..n {
        let p = (i..n).max_by(|&p, &q| a[p][i].abs().total_cmp(&a[q][i].abs()))?;
        if a[p][i].abs() < 1e-12 {
            return None;
        }
        a.swap(i, p);
        y.swap(i, p);
        for r in i + 1..n {
            let k = a[r][i] / a[i][i];
            for c in i..n {
                a[r][c] -= k * a[i][c];
            }
            y[r] -= k * y[i];
        }
    }
    for i in (0..n).rev() {
        let known: f64 = (i + 1..n).map(|c| a[i][c] * y[c]).sum();
        y[i] = (y[i] - known) / a[i][i];
    }
    Some(y)
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Counts whose start profile is exactly signature `which`, over an even body.
    fn library(which: usize) -> Counts {
        let mut c = [[250_000u64; 4]; 31];
        for cycle in 1..PROFILE {
            for b in 0..4 {
                let share = 0.26 * signatures()[which][(cycle - 1) * 4 + b].exp2() - 0.01;
                c[cycle][b] = (share.max(0.0) * 1e6).round() as u64;
            }
        }
        c
    }

    #[test]
    fn hexamer_score_tells_the_chemistries_apart() {
        assert!((hexamer_score(&library(0), 3000) - 1.0).abs() < 0.1);
        assert!(hexamer_score(&library(1), 3000) < 0.1);
        assert!(hexamer_score(&library(2), 3000) < 0.1);
        assert_eq!(hexamer_score(&[[250; 4]; 31], 3000), 0.0);
        assert_eq!(hexamer_score(&library(0), 199), 0.0);
    }

    #[test]
    fn gc_delta_needs_a_pulse_not_a_plateau() {
        let mut c = [[25u64; 4]; 31];
        assert_eq!(gc_delta(&c), 0.0);
        c[..6].fill([20, 30, 30, 20]);
        assert!((gc_delta(&c) - 0.1).abs() < 1e-9);
        c[6..12].fill([20, 30, 30, 20]);
        assert!(gc_delta(&c).abs() < 1e-9);
    }
}
