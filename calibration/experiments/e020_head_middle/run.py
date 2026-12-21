"""E020: do a run's first reads and its middle agree? (#60, the `conflicting` tier)

E019 found runs whose head isn't representative: PRJNA400628 holds several libraries per
run (LSU 0% in the first 3k reads, 6-29% by 10k), and `p_stable` can't see that. This
fetches 3,000 reads from inside every benchmark run (`fastq-dump -N`, NCBI; cheap, E006),
starting a quarter of the way in by the archive count: ENA's read_count counts both
mates for some ERR runs (twice the spots), so half of it can land on the last spot. A
quarter is past the head either way, and the middle when the count is doubled. It computes features with the shipped code, decides head and middle separately, and
asks how often they disagree and whether disagreement marks errors.
Runs with an archive count under 6,000 are skipped: the slice would overlap the head.
Usage (from calibration/): SEQSNIFF_CACHE=... uv run python experiments/e020_head_middle/run.py
Writes middle.tsv (middle features), runs.tsv (head vs middle per run) and summary.tsv.
"""

import concurrent.futures as cf
import multiprocessing as mp
import os
from pathlib import Path

import polars as pl

from seqsniff_cal.decide import decide, load_thresholds
from seqsniff_cal.reads import fastq_dump, local_fastq
from seqsniff_cal.signals import v1_features

HERE = Path(__file__).parent
CACHE = Path(os.environ["SEQSNIFF_CACHE"])
feat = pl.read_csv(HERE / "../../../benchmark/features.tsv", separator="\t", infer_schema_length=None)
T = load_thresholds()
N = 3000


def middle(row: dict) -> dict:
    rc = int(row["ena_read_count"] or 0)
    if rc < 2 * N:
        return {"run_accession": row["run_accession"], "mid_start": None}
    start = rc // 4
    try:
        reads = fastq_dump(row["run_accession"], N, start)  # cached as {run}.sra{start}.3000.fq.gz
    except Exception as e:  # noqa: BLE001
        return {"run_accession": row["run_accession"], "mid_start": start, "error": str(e)[:120]}
    f = v1_features(reads)
    return {"run_accession": row["run_accession"], "mid_start": start, **{f"mid_{k}": v for k, v in f.items()}}


out = HERE / "middle.tsv"
if not out.exists():
    with cf.ThreadPoolExecutor(32) as ex:  # network-bound fetch, then local features
        rows = list(ex.map(middle, feat.select("run_accession", "ena_read_count").to_dicts()))
    pl.DataFrame(rows, infer_schema_length=None).write_csv(out, separator="\t")
mid = pl.read_csv(out, separator="\t", infer_schema_length=None)
d = feat.join(mid, on="run_accession", how="left")
rows = []
for r in d.to_dicts():
    rc = r.get("ena_read_count")
    rc = int(rc) if rc not in (None, "") else None
    head = decide(r, T, rc)
    m = {k[4:]: v for k, v in r.items() if k.startswith("mid_") and k != "mid_start"}
    has_mid = r.get("mid_start") is not None and m.get("reads_sampled") not in (None, "")
    mv = decide(m, T, rc)["verdict"] if has_mid else None
    rows.append({"run_accession": r["run_accession"], "study_accession": r["study_accession"], "split": r["split"],
                 "assay": r["assay"], "origin": "e013" if "E013" in (r["verified"] or "") else "v1",
                 "head_verdict": head["verdict"], "head_p": head["p_stable"], "mid_verdict": mv,
                 "head_lsu": r["rrna_lsu_frac"], "mid_lsu": m.get("rrna_lsu_frac"),
                 "head_amp": r["amplicon_read_frac"], "mid_amp": m.get("amplicon_read_frac"),
                 "head_srna": r.get("srna_frac"), "mid_srna": m.get("srna_frac")})
x = pl.DataFrame(rows).with_columns(
    compared=pl.col("mid_verdict").is_not_null(),
    disagree=pl.col("mid_verdict").is_not_null() & (pl.col("mid_verdict") != pl.col("head_verdict")),
    head_error=pl.col("head_verdict") != pl.col("assay"))
x.write_csv(HERE / "runs.tsv", separator="\t")
s = (x.filter(pl.col("compared")).group_by("disagree")
     .agg(runs=pl.len(), studies=pl.col("study_accession").n_unique(), errors=pl.col("head_error").sum(),
          error_rate=pl.col("head_error").mean().round(3)).sort("disagree"))
s.write_csv(HERE / "summary.tsv", separator="\t")
with pl.Config(tbl_rows=60, tbl_width_chars=220):
    print("compared:", int(x["compared"].sum()), "of", x.height)
    print(s)
    print(x.filter(pl.col("disagree")).group_by("study_accession", "split", "assay", "head_verdict", "mid_verdict")
          .agg(pl.len(), pl.col("head_error").sum().alias("head_wrong")).sort("len", descending=True))
