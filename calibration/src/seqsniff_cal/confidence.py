"""Sampling uncertainty for the decision rule (#60): how likely a verdict is to hold
with more reads.

Each threshold in the rule compares a fraction of reads with a cut-off. With k of n reads
the true fraction has a Beta(k + 1, n - k + 1) posterior (uniform prior), so the chance
that a comparison would come out the same with unlimited reads is a Beta tail. A
verdict's `p_stable` is the product of those chances over the comparisons the rule
evaluated on its way to the verdict. That treats the fractions as independent; it's an
approximation (they share reads) and errs toward lower values.
The Rust port (src/confidence.rs) uses the same algorithm.
"""

import math


def betainc(a: float, b: float, x: float) -> float:
    """Regularized incomplete beta I_x(a, b), by Lentz's continued fraction."""
    if x <= 0.0:
        return 0.0
    if x >= 1.0:
        return 1.0
    ln = math.lgamma(a + b) - math.lgamma(a) - math.lgamma(b) + a * math.log(x) + b * math.log1p(-x)
    if x > (a + 1.0) / (a + b + 2.0):  # converges faster on the other side
        return 1.0 - math.exp(ln) * _betacf(b, a, 1.0 - x) / b
    return math.exp(ln) * _betacf(a, b, x) / a


def _betacf(a: float, b: float, x: float) -> float:
    tiny, eps = 1e-300, 1e-15
    c, d = 1.0, 1.0 - (a + b) * x / (a + 1.0)
    d = 1.0 / (d if abs(d) > tiny else tiny)
    h = d
    for m in range(1, 1000):
        m2 = 2 * m
        for num in (
            m * (b - m) * x / ((a + m2 - 1) * (a + m2)),
            -(a + m) * (a + b + m) * x / ((a + m2) * (a + m2 + 1)),
        ):
            d = 1.0 + num * d
            d = 1.0 / (d if abs(d) > tiny else tiny)
            c = 1.0 + num / c
            c = c if abs(c) > tiny else tiny
            h *= d * c
        if abs(d * c - 1.0) < eps:
            break
    return h


def p_at_least(k: int, n: int, t: float) -> float:
    """P(true fraction >= t) given k of n reads, under a uniform prior."""
    if n <= 0:
        return 0.5
    return 1.0 - betainc(k + 1.0, n - k + 1.0, t)


def p_same(k: int, n: int, t: float, outcome: bool) -> float:
    """Chance that "fraction >= t" keeps `outcome` (as the rule evaluated it) with
    unlimited reads, given k of n reads."""
    p = p_at_least(k, n, t)
    return p if outcome else 1.0 - p
