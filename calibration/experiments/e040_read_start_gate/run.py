"""E040: score versions of a read-start check on the benchmark. Needs $SEQSNIFF_CACHE (for the entropy column)."""

import os
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np
import polars as pl

import seqsniff_cal.priming as priming
from seqsniff_cal.decide import decide, load_thresholds
from seqsniff_cal.reads import local_fastq
from seqsniff_cal.signals import v1_features

HERE = Path(__file__).resolve().parent
T = load_thresholds()
GRID_U = [round(x, 2) for x in np.arange(0.05, 0.96, 0.01)]
GRID_E = [round(x, 2) for x in np.arange(0.05, 1.96, 0.01)]
GRID_K = [0.3, 0.4, 0.5, 0.6, 0.7]


def min_entropy(run: str) -> dict:
    """Lowest base entropy (bits) at any one of read cycles 1-15."""
    seen = []
    real = priming.start_counts
    priming.start_counts = lambda s: seen.append(real(s)) or seen[-1]
    try:
        v1_features(local_fastq(f"{os.environ['SEQSNIFF_CACHE']}/{run}.sra1.3000.fq.gz"))
    finally:
        priming.start_counts = real
    if not seen:
        return {"run_accession": run, "min_cycle_entropy": None}
    c = max(seen, key=lambda m: m.sum())[:15].astype(float)
    p = c / np.maximum(c.sum(1, keepdims=True), 1)
    h = -(np.where(p > 0, p * np.log2(np.where(p > 0, p, 1)), 0)).sum(1)
    return {"run_accession": run, "min_cycle_entropy": round(float(h.min()), 3)}


def base(r: dict) -> tuple[str, str]:
    rc = r["ena_read_count"]
    v = decide(r, T, int(rc) if rc not in (None, "") else None)
    return str(v["verdict"]), str(v["reason"])


def fixed(kind: str, u: float, k: float) -> pl.Expr:
    if kind == "E":
        return (pl.col("min_cycle_entropy") < u).fill_null(False)
    e = pl.col("uniq20_frac") < u
    return (e & (pl.col("kmer_shared_frac") >= k) if kind == "UK" else e).fill_null(False)


def apply(d: pl.DataFrame, where: str, hit: pl.Expr) -> pl.Series:
    lsu = pl.col("reason").str.ends_with("LSU rRNA reads")
    at = (lsu | (pl.col("rule") == "mixed")) if where == "gate" else (pl.col("rule") != "low-info")
    return d.select(pl.when(at & hit).then(pl.lit("amplicon")).otherwise("rule").alias("v"))["v"]


def lost(d: pl.DataFrame, v: pl.Series) -> int:
    return int(((d["rule"] == d["assay"]) & (v != d["assay"])).sum())


if __name__ == "__main__":
    d = pl.read_csv(HERE / "../../../benchmark/features.tsv", separator="\t", infer_schema_length=None)
    ent = HERE / "min_cycle_entropy.tsv"
    if not ent.exists():
        with ProcessPoolExecutor(12) as ex:
            pl.DataFrame(list(ex.map(min_entropy, d["run_accession"], chunksize=16)), infer_schema_length=None).write_csv(ent, separator="\t")
    d = d.join(pl.read_csv(ent, separator="\t"), on="run_accession", how="left", validate="1:1")
    b = [base(r) for r in d.to_dicts()]
    d = d.with_columns(rule=pl.Series([x[0] for x in b]), reason=pl.Series([x[1] for x in b]))
    tr = d.filter(pl.col("split") == "train")
    print("rule accuracy", round((d["rule"] == d["assay"]).mean(), 4), "runs", d.height, "train", tr.height)
    rows = []
    for where in ("gate", "first"):
        for kind in ("U", "UK", "E"):
            best = (0.0, 0.0)
            for k in GRID_K if kind == "UK" else [0.0]:
                top = 0.0
                for u in GRID_E if kind == "E" else GRID_U:
                    if lost(tr, apply(tr, where, fixed(kind, u, k))):
                        break
                    top = u
                best = max(best, (top, k))
            u, k = round(best[0] / 2, 2), best[1]
            v = apply(d, where, fixed(kind, u, k))
            ch = d.with_columns(new=v).filter(pl.col("new") != pl.col("rule"))
            rows.append(dict(where=where, test=kind, safe_up_to=best[0], cutoff=u, k=k, changed=ch.height, lost=lost(d, v),
                             fixed=int(((d["rule"] != d["assay"]) & (v == d["assay"])).sum()),
                             accuracy=round((v == d["assay"]).mean(), 4),
                             changed_studies=ch["study_accession"].n_unique()))
            for r in ch.group_by("study_accession", "assay", "rule").len().sort("study_accession").rows():
                print("  ", where, kind, r)
    out = pl.DataFrame(rows)
    out.write_csv(HERE / "scores.tsv", separator="\t")
    pl.Config.set_tbl_cols(20)
    print(out)
    b92 = (pl.col("uniq20_frac") >= 0.6) & (pl.col("primer_any_frac") < 0.1) & (pl.col("rule") == "amplicon")
    print("#92 would block:", d.filter(b92).group_by("assay").agg(n=pl.len(), studies=pl.col("study_accession").n_unique()).rows())
