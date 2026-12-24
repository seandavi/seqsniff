"""Random-hexamer priming at read starts, the mark of cDNA (E030, E031).

The Rust port is src/priming.rs; `just parity` checks the two agree. Two measures must agree
in the rule, because each alone is fooled by some DNA kits: `gc_delta` by some Nanopore libraries,
`hexamer_score` by some enzymatic fragmentation.
"""

from __future__ import annotations

from functools import cache
from pathlib import Path

import numpy as np

SIGNATURES = Path(__file__).resolve().parents[3] / "reference" / "start_signatures.tsv"
START_CYCLES = 30  # counted one by one; cycles 31-300 are pooled in the last row
PREFIX = 300
PROFILE = 13  # cycles in the start profile; cycle 1 is left out of the fit
MIN_INSERTS = 200
_CODE = np.full(256, 4, dtype=np.uint8)
_CODE[np.frombuffer(b"ACGT", dtype=np.uint8)] = np.arange(4)


def start_counts(inserts: list[str]) -> np.ndarray:
    """Base counts (ACGT) for read cycles 1-30, then 31-300 pooled: 31 x 4."""
    out = np.zeros((START_CYCLES + 1, 5))
    row = np.minimum(np.arange(PREFIX), START_CYCLES)
    for s in inserts:
        c = _CODE[np.frombuffer(s[:PREFIX].encode(), dtype=np.uint8)]
        np.add.at(out, (row[: len(c)], c), 1)
    return out[:, :4]


def gc_delta(counts: np.ndarray) -> float:
    """GC in cycles 1-6 above cycles 16-30, less any excess in cycles 7-12."""
    body = counts[15:30].sum(0)
    if not body.sum():
        return 0.0
    n = counts[:12].sum(1)
    gc = counts[:12, 1:3].sum(1) / np.maximum(n, 1) - body[1:3].sum() / body.sum()
    gc = np.where(n > 0, gc, 0.0)
    return float((gc[:6].sum() - max(0.0, gc[6:].sum())) / 6)


@cache
def signatures() -> np.ndarray:
    """48 x 3: cycles 2-13 by ACGT for hexamer cDNA, Tn5 and enzymatic fragmentation."""
    sig: dict[str, list[float]] = {"hexamer": [], "tn5": [], "enzymatic": []}
    for line in SIGNATURES.read_text().splitlines()[1:]:
        name, cycle, *values = line.split("\t")
        if 2 <= int(cycle) <= PROFILE:
            sig[name] += map(float, values)
    return np.array(list(sig.values())).T


def hexamer_score(counts: np.ndarray, inserts: int) -> float:
    """Weight of the hexamer signature in the start profile (least squares with the other two,
    no negative weights) times the share of the profile explained."""
    if inserts < MIN_INSERTS:
        return 0.0
    start = counts[1:PROFILE] / np.maximum(1, counts[1:PROFILE].sum(1, keepdims=True))
    body = counts[20:].sum(0)
    x = np.log2((start + 0.01) / (body / max(1, body.sum()) + 0.01)).ravel()
    total = best = float(x @ x)
    hexamer = 0.0
    for used in ((0,), (1,), (2,), (0, 1), (0, 2), (1, 2), (0, 1, 2)):
        a = signatures()[:, used]
        w = np.linalg.lstsq(a, x, rcond=None)[0]
        residual = float(((x - a @ w) ** 2).sum())
        if (w >= 0).all() and residual < best:
            best, hexamer = residual, float(w[0]) if used[0] == 0 else 0.0
    return hexamer * (1 - best / total) if total else 0.0


def priming_features(seqs: list[str]) -> dict[str, float]:
    """The two features, from adapter-trimmed inserts of 30+ bases."""
    long = [s for s in seqs if len(s) >= 40]
    return {
        "start_gc_delta": round(gc_delta(start_counts(list({s[:PREFIX] for s in seqs}))), 4),
        "hexamer_score": round(hexamer_score(start_counts(long), len(long)), 3),
    }
