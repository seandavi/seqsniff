"""E016: should the start-anchor tag be skipped for long reads and very short reads?

E015 found ONT adapters (long reads) and 35-50 bp reads (SOLiD, cfDNA, clinical mNGS)
turning shotgun runs into amplicon/mixed through the anchor tag. This recomputes every
benchmark run's features from the cached reads with the anchor tag off, then scores
variants that use the no-anchor `amplicon_read_frac` only for runs outside a read-length
band. Nothing shipped changes here.
Usage (from calibration/): SEQSNIFF_CACHE=... uv run python experiments/e016_anchor_gating/run.py
Writes noanchor.tsv (per-run features without the anchor tag), scores.tsv, changes.tsv.
"""

import concurrent.futures as cf
import multiprocessing as mp
import os
from pathlib import Path

import polars as pl

from seqsniff_cal import signals
from seqsniff_cal.decide import decide, load_thresholds
from seqsniff_cal.reads import local_fastq

HERE = Path(__file__).parent
BENCH = HERE / "../../../benchmark"
CACHE = Path(os.environ["SEQSNIFF_CACHE"])
feat = pl.read_csv(BENCH / "features.tsv", separator="\t", infer_schema_length=None)
T = load_thresholds()


def no_anchor(run: str) -> dict:
    signals.ANCHOR_TAG_MIN = 2.0  # never reached: the anchor never tags reads
    f = signals.v1_features(local_fastq(CACHE / f"{run}.sra1.3000.fq.gz", 3000))
    return {"run_accession": run, "amplicon_read_frac_noanchor": f.get("amplicon_read_frac", 0.0)}


out = HERE / "noanchor.tsv"
if not out.exists():
    with cf.ProcessPoolExecutor(32, mp_context=mp.get_context("fork")) as ex:
        rows = list(ex.map(no_anchor, feat["run_accession"].to_list(), chunksize=8))
    pl.DataFrame(rows).write_csv(out, separator="\t")
na = pl.read_csv(out, separator="\t")
d = feat.join(na, on="run_accession")

VARIANTS = {  # name: (min_len, max_len) of median read length where the anchor tag is kept
    "shipped": (0, 10**9),
    "skip_long": (0, 1000),
    "skip_short": (60, 10**9),
    "skip_long_and_short": (60, 1000),
    "never": (10**9, 0),
}
scores, changes = [], []
for name, (lo, hi) in VARIANTS.items():
    for r in d.to_dicts():
        keep = lo <= int(r["read_len_median"] or 0) <= hi
        rr = dict(r)
        if not keep:
            rr["amplicon_read_frac"] = r["amplicon_read_frac_noanchor"]
        rc = r.get("ena_read_count")
        v = decide(rr, T, int(rc) if rc not in (None, "") else None)["verdict"]
        origin = "e013" if "E013" in (r["verified"] or "") else "v1"
        scores.append({"variant": name, "origin": origin, "split": r["split"], "ok": v == r["assay"]})
        changes.append({"variant": name, "run_accession": r["run_accession"], "study_accession": r["study_accession"],
                        "origin": origin, "split": r["split"], "assay": r["assay"], "verdict": v,
                        "read_len_median": r["read_len_median"]})
s = (pl.DataFrame(scores).group_by("variant", "origin", "split").agg(runs=pl.len(), correct=pl.col("ok").sum())
     .with_columns(accuracy=(pl.col("correct") / pl.col("runs")).round(3)).sort("variant", "origin", "split"))
s.write_csv(HERE / "scores.tsv", separator="\t")
c = pl.DataFrame(changes)
base = c.filter(pl.col("variant") == "shipped").select("run_accession", pl.col("verdict").alias("shipped"))
diff = c.join(base, on="run_accession").filter(pl.col("verdict") != pl.col("shipped"))
diff.write_csv(HERE / "changes.tsv", separator="\t")
with pl.Config(tbl_rows=40, tbl_width_chars=200):
    print(s.pivot(on="variant", index=["origin", "split"], values="accuracy"))
    print(diff.group_by("variant", "study_accession", "assay", "shipped", "verdict").len().sort("variant", "len",
                                                                                               descending=[False, True]))
