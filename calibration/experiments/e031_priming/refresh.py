"""E031: add the priming columns to benchmark/features.tsv from the cached reads, and write
the shipped rule's verdict for every benchmark run (verdicts.tsv, the Rust test's fixture)."""

import os
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import polars as pl

from seqsniff_cal.decide import decide, load_thresholds
from seqsniff_cal.reads import local_fastq
from seqsniff_cal.signals import v1_features

HERE = Path(__file__).resolve().parent
FEATURES = HERE / "../../../benchmark/features.tsv"
NEW = ["start_gc_delta", "hexamer_score"]


def priming(run: str) -> dict:
    f = v1_features(local_fastq(f"{os.environ['SEQSNIFF_CACHE']}/{run}.sra1.3000.fq.gz"))
    return {"run_accession": run} | {k: f.get(k) for k in NEW}


if __name__ == "__main__":
    d = pl.read_csv(FEATURES, separator="\t", infer_schema_length=None)
    with ProcessPoolExecutor(8) as ex:
        new = pl.DataFrame(list(ex.map(priming, d["run_accession"], chunksize=16)), infer_schema_length=None)
    d = d.drop([c for c in NEW if c in d.columns]).join(new, on="run_accession", how="left", maintain_order="left")
    d.write_csv(FEATURES, separator="\t")
    t = load_thresholds()
    rows = []
    for r in d.to_dicts():
        rc = int(r["ena_read_count"]) if r["ena_read_count"] not in (None, "") else None
        v = decide(r, t, rc)
        rows.append({k: r[k] for k in ("run_accession", "study_accession", "split", "assay")} | {"verdict": v["verdict"], "reason": v["reason"]})
    pl.DataFrame(rows).write_csv(HERE / "verdicts.tsv", separator="\t")
