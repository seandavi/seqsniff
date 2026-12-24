# /// script
# requires-python = ">=3.12"
# dependencies = ["polars>=1", "numpy"]
# ///
"""Both priming scores from `--slices` base counts, against the values computed from the reads.

  from_counts.py SLICES.tsv    (written by seqsniff 0.2.2 on the benchmark's cached reads)
"""
import sys
from pathlib import Path

import numpy as np
import polars as pl

HERE = Path(__file__).resolve().parent


def counts(text: str) -> np.ndarray:
    return np.array([[float(x) for x in g.split(",")] for g in text.split(";")])  # 31 x ACGT


def gc_delta_and_palindrome(distinct: str) -> tuple[float, float]:
    """astra/features.py start_scores()."""
    c = counts(distinct)[:30]
    body = c[15:].sum(0)
    if not body.sum():
        return 0.0, 0.0
    n = c[:12].sum(1, keepdims=True)
    bias = np.where(n > 0, c[:12] / np.maximum(n, 1) - body / body.sum(), 0)
    gc = bias[:, 1] + bias[:, 2]
    dot, norm = (bias[:9] * bias[:9][::-1, ::-1]).sum(), np.sqrt((bias[:9] ** 2).sum())
    return (gc[:6].sum() - max(0, gc[6:].sum())) / 6, dot / norm if norm else 0.0


def signatures() -> np.ndarray:
    d = pl.read_csv(HERE / "fable/reference/start_signatures.tsv", separator="\t").filter(pl.col("cycle") >= 2)
    return np.stack([d.filter(pl.col("signature") == s).sort("cycle").select("A", "C", "G", "T").to_numpy().ravel()
                     for s in ("hexamer", "tn5", "enzymatic")], axis=1)


SIG = signatures()


def hexamer_score(all_inserts: str) -> float:
    """fable/features.py hexamer_score()."""
    c = counts(all_inserts)
    if c[0].sum() < 200:  # about 200 inserts of 40+ bases (N in cycle 1 isn't counted)
        return 0.0
    f, b = c[:13] / np.maximum(1, c[:13].sum(1, keepdims=True)), c[20:].sum(0)
    x = np.log2((f + 0.01) / (b / max(1, b.sum()) + 0.01))[1:].ravel()
    total = best = float((x**2).sum())
    hexamer = 0.0
    for sub in ((0,), (1,), (2,), (0, 1), (0, 2), (1, 2), (0, 1, 2)):
        beta, *_ = np.linalg.lstsq(SIG[:, sub], x, rcond=None)
        ssr = float(((x - SIG[:, sub] @ beta) ** 2).sum())
        if (beta >= 0).all() and ssr < best:
            best, hexamer = ssr, float(beta[0]) if sub[0] == 0 else 0.0
    return hexamer * (1 - best / total) if total > 0 else 0.0


if __name__ == "__main__":
    s = pl.read_csv(sys.argv[1], separator="\t", infer_schema_length=0).filter(pl.col("slice") == "head")
    want = pl.concat([
        pl.read_csv(HERE / "astra/new_features.tsv", separator="\t").join(pl.read_csv(HERE / "fable/new_features.tsv", separator="\t"), on="run_accession"),
        pl.read_csv(HERE / "frozen.tsv", separator="\t", infer_schema_length=None)], how="diagonal_relaxed")
    W = {r["run_accession"]: r for r in want.to_dicts()}
    diff: dict[str, list[float]] = {"hexamer_gc_delta": [], "palindrome9": [], "hexamer_score": []}
    worst = {}
    for r in s.iter_rows(named=True):
        run = Path(r["run_accession"]).name.split(".")[0]
        if not r["start_counts"]:
            continue
        gc, pal = gc_delta_and_palindrome(r["start_counts_distinct"])
        for k, v in (("hexamer_gc_delta", gc), ("palindrome9", pal), ("hexamer_score", hexamer_score(r["start_counts"]))):
            e = abs(v - W[run][k])
            diff[k].append(e)
            worst[k] = max(worst.get(k, (0, "")), (e, run))
    for k, v in diff.items():
        print(f"{k}: {len(v)} runs, largest difference {max(v):.4f} ({worst[k][1]}), over 0.001: {sum(x > 0.001 for x in v)}")
