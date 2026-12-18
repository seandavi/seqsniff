"""E006: is the head of a run representative? (issue #23)

For a stratified sample of benchmark runs (up to 3 per study and platform), read 3,000
spots from the start, the middle and the end of the run via fastq-dump -N/-X (NCBI
serves only the blobs it needs), compute v1 features and verdicts for each slice, and
compare them with the head.
Usage (from calibration/): SEQSNIFF_CACHE=... uv run python experiments/e006_sampling_bias/run.py
"""

import concurrent.futures as cf
from pathlib import Path

import polars as pl

from seqsniff_cal.decide import decide, load_thresholds
from seqsniff_cal.reads import fastq_dump
from seqsniff_cal.signals import v1_features

HERE = Path(__file__).parent
N = 3000
KEYS = ["amplicon_read_frac", "rrna_ssu_frac", "rrna_lsu_frac", "uniq20_frac", "dup_read_frac",
        "gc_mean", "informative_frac", "kmer_shared_frac"]
T = load_thresholds()


def one(row: dict) -> list[dict]:
    spots = int(row["ena_read_count"])
    out = []
    for where, start in (("head", 1), ("middle", max(1, spots // 2 - N // 2)), ("tail", max(1, spots - N))):
        try:
            reads = fastq_dump(row["run_accession"], N, start)
        except Exception as e:  # noqa: BLE001
            out.append({"run_accession": row["run_accession"], "slice": where, "error": str(e)[:100]})
            continue
        f = v1_features(reads)
        d = decide(f, T, spots)
        out.append({"run_accession": row["run_accession"], "slice": where, "start": start,
                    "verdict": d["verdict"], **{k: f.get(k) for k in KEYS}})
    return out


if __name__ == "__main__":
    lab = pl.read_csv(HERE / "../../../benchmark/features.tsv", separator="\t", infer_schema_length=None)
    pick = (lab.filter(pl.col("ena_read_count") >= 30_000)
            .sort("run_accession")
            .filter(pl.int_range(pl.len()).over("study_accession", "ena_instrument_platform") < 3))
    with cf.ThreadPoolExecutor(6) as ex:
        rows = [x for xs in ex.map(one, pick.to_dicts()) for x in xs]
    df = pl.DataFrame(rows, infer_schema_length=None).join(
        pick.select("run_accession", "study_accession", "assay", "ena_instrument_platform"), on="run_accession")
    df.write_csv(HERE / "slices.tsv", separator="\t")
    head = df.filter(pl.col("slice") == "head").drop("slice", "start", "study_accession", "assay", "ena_instrument_platform")
    cmp = (df.filter(pl.col("slice") != "head")
           .join(head, on="run_accession", suffix="_head")
           .with_columns(verdict_changed=pl.col("verdict") != pl.col("verdict_head"),
                         **{f"d_{k}": (pl.col(k) - pl.col(f"{k}_head")).abs() for k in KEYS}))
    cmp.write_csv(HERE / "compare.tsv", separator="\t")
    summ = cmp.group_by("slice").agg(pl.len().alias("runs"), pl.col("verdict_changed").sum().alias("verdicts_changed"),
                                     *[pl.col(f"d_{k}").median().alias(f"med_d_{k}") for k in KEYS],
                                     *[pl.col(f"d_{k}").quantile(0.95).alias(f"q95_d_{k}") for k in KEYS])
    summ.write_csv(HERE / "summary.tsv", separator="\t")
    with pl.Config(tbl_rows=50, tbl_width_chars=250):
        print(summ.transpose(include_header=True))
        print(cmp.filter(pl.col("verdict_changed")).select("run_accession", "study_accession", "assay", "slice", "verdict_head", "verdict", "amplicon_read_frac_head", "amplicon_read_frac"))
