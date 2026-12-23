"""E027: score the shipped rule on benchmark batch 4 (non-human vertebrates), untouched.

Same measures as E025: accuracy, recall by class, the four confidence tiers, label flags,
and a bootstrap over studies. Run from calibration/ with SEQSNIFF_CACHE set and fastq-dump on
PATH. The slice from inside each run is fetched once and kept in middle.tsv.
"""

import concurrent.futures as cf
import random
from pathlib import Path

import polars as pl

from seqsniff_cal.decide import LABEL_CLAIMS, decide, label_check, load_thresholds
from seqsniff_cal.reads import fastq_dump
from seqsniff_cal.signals import v1_features

HERE = Path(__file__).parent
T = load_thresholds()
N = 3000
BATCH = "E027 batch 4"

d = pl.read_csv(HERE / "../../../benchmark/features.tsv", separator="\t", infer_schema_length=None).filter(
    pl.col("verified").fill_null("").str.contains(BATCH, literal=True))
picks = pl.concat([pl.read_csv(f, separator="\t") for f in sorted(HERE.glob("picked_studies*.tsv"))]).select(
    study_accession="study", host_group="host_group")
d = d.join(picks, on="study_accession", how="left")


def middle(r: dict) -> dict:
    rc = int(r["ena_read_count"] or 0)
    out = {"run_accession": r["run_accession"], "mid_error": ""}
    if rc < 2 * N:
        return out
    try:
        return out | {f"mid_{k}": v for k, v in v1_features(fastq_dump(r["run_accession"], N, rc // 4)).items()}
    except Exception as e:  # noqa: BLE001 - recorded; the run then has no `conflicting` check
        return out | {"mid_error": str(e)[:100]}


mid_path = HERE / "middle.tsv"
have = pl.read_csv(mid_path, separator="\t", infer_schema_length=None) if mid_path.exists() else None
todo = d if have is None else d.join(have, on="run_accession", how="anti")
if todo.height:
    with cf.ThreadPoolExecutor(8) as ex:  # the corpus survey is using most of the bandwidth
        new = pl.DataFrame(list(ex.map(middle, todo.to_dicts())), infer_schema_length=None)
    have = new if have is None else pl.concat([have, new], how="diagonal_relaxed")
    have.sort("run_accession").write_csv(mid_path, separator="\t")
assert have is not None

lo, hi = T["confidence"]["train_read_len"]
rows = []
for r in d.join(have, on="run_accession", how="left").to_dicts():
    rc = int(r["ena_read_count"]) if r["ena_read_count"] not in (None, "") else None
    v = decide(r, T, rc)
    m = {k[4:]: x for k, x in r.items() if k.startswith("mid_")}
    mv = decide(m, T, rc)["verdict"] if m.get("reads_sampled") not in (None, "") else None
    if r["ena_instrument_platform"] not in T["confidence"]["train_platforms"] or not lo <= r["read_len_median"] <= hi:
        tier = "unlike-training"
    elif mv is not None and mv != v["verdict"]:
        tier = "conflicting"
    elif float(v["p_stable"]) < T["confidence"]["min_p_stable"]:
        tier = "near-threshold"
    else:
        tier = "clear"
    strategy = r["ena_library_strategy"] or ""
    claim = LABEL_CLAIMS.get(strategy)
    rows.append({
        "run_accession": r["run_accession"], "study_accession": r["study_accession"], "host_group": r["host_group"],
        "organism": r["ena_scientific_name"], "assay": r["assay"], "verdict": v["verdict"], "reason": v["reason"],
        "p_stable": v["p_stable"], "mid_verdict": mv, "tier": tier, "platform": r["ena_instrument_platform"],
        "read_len_median": r["read_len_median"], "strategy": strategy,
        "flag": label_check(str(v["verdict"]), strategy) != "",
        "mislabeled": claim is not None and r["assay"] != "low-info" and claim != r["assay"],
        "amplicon_read_frac": r["amplicon_read_frac"], "rrna_ssu_frac": r["rrna_ssu_frac"],
        "rrna_lsu_frac": r["rrna_lsu_frac"], "srna_frac": r["srna_frac"], "rrna_plus_frac": r["rrna_plus_frac"],
        "ok": v["verdict"] == r["assay"]})
x = pl.DataFrame(rows, infer_schema_length=None).sort("study_accession", "run_accession")
x.write_csv(HERE / "runs.tsv", separator="\t")


def table(by: str) -> pl.DataFrame:
    t = x.group_by(by).agg(runs=pl.len(), studies=pl.col("study_accession").n_unique(), correct=pl.col("ok").sum(),
                           accuracy=pl.col("ok").mean().round(3)).sort(by)
    t.write_csv(HERE / f"by_{by}.tsv", separator="\t")
    return t


by_study = {s: g for s, g in x.group_by("study_accession")}
keys, rng, boot = sorted(by_study), random.Random(27), []
for _ in range(2000):
    s = pl.concat([by_study[rng.choice(keys)] for _ in keys])
    c = s.filter(pl.col("tier") == "clear")
    boot.append((s["ok"].mean(), 1 - c["ok"].mean() if c.height else 0.0, c.height / s.height))
b = pl.DataFrame(boot, schema=["accuracy", "clear_error", "clear_coverage"], orient="row")
c = x.filter(pl.col("tier") == "clear")
point = [x["ok"].mean(), 1 - c["ok"].mean(), c.height / x.height]
pl.DataFrame({"stat": b.columns, "point": [round(p, 3) for p in point],
              "lo95": [round(b[k].quantile(0.025), 3) for k in b.columns],
              "hi95": [round(b[k].quantile(0.975), 3) for k in b.columns]}).write_csv(HERE / "bootstrap.tsv", separator="\t")
with pl.Config(tbl_rows=80, tbl_width_chars=170, fmt_str_lengths=50):
    print(f"{x.height} runs, {len(keys)} studies; middle errors {int((have['mid_error'].fill_null('') != '').sum())}")
    for k in ("assay", "tier", "host_group", "platform"):
        print(table(k))
    print(pl.read_csv(HERE / "bootstrap.tsv", separator="\t"))
    print(x.filter(~pl.col("ok")).group_by("study_accession", "host_group", "assay", "verdict", "tier").len().sort("study_accession"))
    print("flags:", x.filter("flag").height, "true:", x.filter(pl.col("flag") & pl.col("mislabeled")).height,
          "mislabeled runs:", x.filter("mislabeled").height)
