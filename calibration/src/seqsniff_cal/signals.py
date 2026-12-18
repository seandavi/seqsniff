"""Signal functions: features computed from a list of reads.

v0 reproduces calibration/prototype/probe_v0.py exactly (read-start diversity and
primer hits in the first 40 bases); later signals are added alongside.
"""

from __future__ import annotations

import re
from collections import Counter

from .reads import Read

# Primer name -> regex with IUPAC degeneracy expanded (forward orientation as sequenced).
PRIMERS_V0 = {
    "515F": "GTG[CT]CAGC[AC]GCCGCGGTAA",
    "806R": "GGACTAC[ACGT][ACG]GGGT[AT]TCTAAT",
    "341F": "CCTACGGG[ACGT]GGC[AT]GCAG",
    "785R": "GACTAC[ACT][ACG]GGGTATCTAATCC",
    "27F": "AGAGTTTGAT[AC][CT]TGGCTCAG",
    "338R": "GCTGCCTCCCGTAGGAGT",
    "926R": "CCGTCAATTC[AC]TTT[AG]AGT",
}
_PRIMER_RE = {k: re.compile(v) for k, v in PRIMERS_V0.items()}


def v0_features(reads: list[Read]) -> dict[str, float | int]:
    """Read-start diversity and primer-at-start fractions (the 2026-12-10 probe)."""
    n = len(reads)
    if n == 0:
        return {"reads_sampled": 0}
    seqs = [r.seq for r in reads]
    pre = Counter(s[:20] for s in seqs)
    lens = sorted(len(s) for s in seqs)
    out: dict[str, float | int] = {
        "reads_sampled": n,
        "read_len_median": lens[n // 2],  # upper median, as in the prototype
        "top10_prefix_frac": round(sum(c for _, c in pre.most_common(10)) / n, 3),
        "uniq20_frac": round(len(pre) / n, 3),
    }
    for k, p in _PRIMER_RE.items():
        out[f"primer_{k}"] = round(sum(1 for s in seqs if p.search(s[:40])) / n, 3)
    return out
