//! Sampling uncertainty for the decision rule (#60): how likely a verdict is to hold with
//! more reads. With k of n reads the true fraction has a Beta(k + 1, n - k + 1) posterior
//! (uniform prior); a comparison's chance of keeping its outcome is a Beta tail, and a
//! verdict's `p_stable` is the product over the comparisons the rule evaluated (treated
//! as independent: an approximation that errs low). Same algorithm as
//! `calibration/src/seqsniff_cal/confidence.py`.

fn ln_gamma(x: f64) -> f64 {
    // Lanczos approximation (g = 7, n = 9), accurate to ~1e-15 for x > 0.
    const G: [f64; 9] = [
        0.999_999_999_999_809_9,
        676.520_368_121_885_1,
        -1_259.139_216_722_402_8,
        771.323_428_777_653_1,
        -176.615_029_162_140_6,
        12.507_343_278_686_905,
        -0.138_571_095_265_720_12,
        9.984_369_578_019_572e-6,
        1.505_632_735_149_311_6e-7,
    ];
    if x < 0.5 {
        let pi = std::f64::consts::PI;
        return (pi / (pi * x).sin()).ln() - ln_gamma(1.0 - x);
    }
    let x = x - 1.0;
    let t = x + 7.5;
    let a = G[1..]
        .iter()
        .enumerate()
        .fold(G[0], |acc, (i, g)| acc + g / (x + i as f64 + 1.0));
    0.5 * (2.0 * std::f64::consts::PI).ln() + (x + 0.5) * t.ln() - t + a.ln()
}

fn betacf(a: f64, b: f64, x: f64) -> f64 {
    let (tiny, eps) = (1e-300, 1e-15);
    let clamp = |v: f64| if v.abs() > tiny { v } else { tiny };
    let mut c = 1.0;
    let mut d = 1.0 / clamp(1.0 - (a + b) * x / (a + 1.0));
    let mut h = d;
    for m in 1..1000 {
        let (mf, m2) = (m as f64, 2.0 * m as f64);
        for num in [
            mf * (b - mf) * x / ((a + m2 - 1.0) * (a + m2)),
            -(a + mf) * (a + b + mf) * x / ((a + m2) * (a + m2 + 1.0)),
        ] {
            d = 1.0 / clamp(1.0 + num * d);
            c = clamp(1.0 + num / c);
            h *= d * c;
        }
        if (d * c - 1.0).abs() < eps {
            break;
        }
    }
    h
}

/// Regularized incomplete beta I_x(a, b).
pub fn betainc(a: f64, b: f64, x: f64) -> f64 {
    if x <= 0.0 {
        return 0.0;
    }
    if x >= 1.0 {
        return 1.0;
    }
    let ln = ln_gamma(a + b) - ln_gamma(a) - ln_gamma(b) + a * x.ln() + b * (-x).ln_1p();
    if x > (a + 1.0) / (a + b + 2.0) {
        1.0 - ln.exp() * betacf(b, a, 1.0 - x) / b
    } else {
        ln.exp() * betacf(a, b, x) / a
    }
}

/// P(true fraction >= t) given k of n reads, under a uniform prior.
pub fn p_at_least(k: u64, n: u64, t: f64) -> f64 {
    if n == 0 {
        return 0.5;
    }
    1.0 - betainc(k as f64 + 1.0, (n - k.min(n)) as f64 + 1.0, t)
}

/// Chance that "fraction >= t" keeps `outcome` with unlimited reads, given k of n reads.
pub fn p_same(k: u64, n: u64, t: f64, outcome: bool) -> f64 {
    let p = p_at_least(k, n, t);
    if outcome {
        p
    } else {
        1.0 - p
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn binom_cdf(k: u64, n: u64, p: f64) -> f64 {
        // log-space terms; exact enough for the sizes tested
        (0..=k)
            .map(|i| {
                let ln_c = ln_gamma(n as f64 + 1.0)
                    - ln_gamma(i as f64 + 1.0)
                    - ln_gamma((n - i) as f64 + 1.0);
                (ln_c + i as f64 * p.ln() + (n - i) as f64 * (-p).ln_1p()).exp()
            })
            .sum()
    }

    #[test]
    fn beta_tail_matches_binomial_identity() {
        for (n, k, t) in [
            (10, 3, 0.2),
            (100, 2, 0.02),
            (300, 150, 0.5),
            (3000, 60, 0.02),
            (3000, 0, 0.01),
        ] {
            let got = p_at_least(k, n, t);
            let want = binom_cdf(k, n + 1, t);
            assert!((got - want).abs() < 1e-9, "{n} {k} {t}: {got} vs {want}");
        }
    }

    #[test]
    fn p_same_far_and_at_threshold() {
        assert!(p_same(300, 3000, 0.02, true) > 0.999);
        assert!(p_same(0, 3000, 0.02, false) > 0.999);
        let p = p_same(60, 3000, 0.02, true);
        assert!(p > 0.3 && p < 0.7);
    }
}
