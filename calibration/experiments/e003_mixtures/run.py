"""E003: does `amplicon_read_frac` recover the amplicon share of an in-silico mixture?

Mixes the first reads of train-split shotgun runs (backgrounds) with reads of
train-split amplicon runs (donors) at known fractions, truncating donor reads to the
background's read length, and computes v1 features on each 3,000-read mixture.
Usage (from calibration/): SEQSNIFF_CACHE=... uv run python experiments/e003_mixtures/run.py
"""

import concurrent.futures as cf
import os
import random
from pathlib import Path

import polars as pl

from seqsniff_cal.reads import Read, local_fastq
from seqsniff_cal.signals import v1_features

HERE = Path(__file__).parent
CACHE = Path(os.environ["SEQSNIFF_CACHE"])
FRACS = [0.0, 0.02, 0.05, 0.1, 0.2, 0.3, 0.5, 0.7]
N = 3000


def reads_of(run: str) -> list[Read]:
    return local_fastq(CACHE / f"{run}.sra1.3000.fq.gz")


def one(job: tuple[str, str, str, float, int]) -> dict:
    bg, donor, donor_kind, frac, seed = job
    rng = random.Random(seed)
    b, d = reads_of(bg), reads_of(donor)
    L = sorted(len(r.seq) for r in b)[len(b) // 2]
    k = round(N * frac)
    mix = rng.sample(b, N - k) + [Read(r.name, r.seq[:L], r.qual[:L]) for r in rng.choices(d, k=k)]
    rng.shuffle(mix)
    f = v1_features(mix)
    return {"background": bg, "donor": donor, "donor_kind": donor_kind, "true_frac": frac,
            **{c: f.get(c) for c in ("amplicon_read_frac", "primer_any_frac", "rrna_ssu_frac",
                                     "anchor_frac", "kmer_shared_frac", "start_entropy",
                                     "uniq20_frac", "top10_prefix_frac")}}


if __name__ == "__main__":
    lab = pl.read_csv(HERE / "../../../benchmark/features.tsv", separator="\t", infer_schema_length=None)
    tr = lab.filter((pl.col("split") == "train") & (pl.col("reads_sampled") >= N))
    bgs = (tr.filter((pl.col("assay") == "shotgun") & (pl.col("ena_instrument_platform") == "ILLUMINA"))
           .group_by("study_accession").agg(pl.col("run_accession").sort().head(2)).explode("run_accession")["run_accession"].to_list())
    donors = {  # one donor kind per protocol
        "16S V4, primer trimmed (EMP)": "PRJEB11419",
        "16S V4, primer + spacer": "PRJNA911205",
        "16S V3-V4, primer kept": "PRJNA208535",
        "ITS1, primer trimmed": "PRJNA932855",
        "16S full-length (PacBio)": "PRJNA1027760",
    }
    jobs = []
    for kind, st in donors.items():
        cand = tr.filter((pl.col("study_accession") == st) & (pl.col("assay") == "amplicon"))
        if kind.startswith("ITS"):
            cand = cand.filter(pl.col("target") == "ITS1")
        if "V3-V4" in kind:
            cand = cand.filter(pl.col("target") == "16S V3-V4")
        donor = cand["run_accession"].sort()[0]
        for i, bg in enumerate(bgs):
            for f in FRACS:
                jobs.append((bg, donor, kind, f, i))
    with cf.ProcessPoolExecutor(16) as ex:
        rows = list(ex.map(one, jobs, chunksize=4))
    df = pl.DataFrame(rows)
    df.write_csv(HERE / "mixtures.tsv", separator="\t")
    summ = (df.group_by("donor_kind", "true_frac")
            .agg(pl.len().alias("n"), pl.col("amplicon_read_frac").median().alias("est_med"),
                 pl.col("amplicon_read_frac").quantile(0.05).alias("est_q05"),
                 pl.col("amplicon_read_frac").quantile(0.95).alias("est_q95"))
            .sort("donor_kind", "true_frac"))
    summ.write_csv(HERE / "summary.tsv", separator="\t")
    with pl.Config(tbl_rows=100, tbl_width_chars=200):
        print(summ)
