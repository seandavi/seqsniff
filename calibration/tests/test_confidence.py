import math

from seqsniff_cal.confidence import betainc, p_at_least, p_same


def binom_cdf(k: int, n: int, p: float) -> float:
    return sum(math.comb(n, i) * p**i * (1 - p) ** (n - i) for i in range(k + 1))


def test_beta_tail_matches_binomial_identity():
    # P(Beta(k+1, n-k+1) >= t) = P(Binomial(n+1, t) <= k)
    for n, k, t in [
        (10, 3, 0.2),
        (100, 2, 0.02),
        (300, 150, 0.5),
        (3000, 60, 0.02),
        (3000, 0, 0.01),
    ]:
        assert abs(p_at_least(k, n, t) - binom_cdf(k, n + 1, t)) < 1e-9, (n, k, t)


def test_betainc_edges_and_symmetry():
    assert betainc(2, 3, 0.0) == 0.0 and betainc(2, 3, 1.0) == 1.0
    assert abs(betainc(2.5, 4.0, 0.3) + betainc(4.0, 2.5, 0.7) - 1.0) < 1e-12


def test_p_same_is_high_far_from_threshold_and_half_at_it():
    assert p_same(300, 3000, 0.02, True) > 0.999  # 10% vs a 2% cut-off
    assert p_same(0, 3000, 0.02, False) > 0.999
    assert 0.3 < p_same(60, 3000, 0.02, True) < 0.7  # right at the cut-off
