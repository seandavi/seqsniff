"""E002 part 2: LSU made specific by removing SSU k-mers; per-target fractions for the
chosen configurations. Writes rrna_final.tsv and summary_final.tsv."""

import concurrent.futures as cf
import os
from pathlib import Path

import numpy as np
import polars as pl

from seqsniff_cal.reads import Read, local_fastq
from seqsniff_cal.rrna import rrna_read_flags
from seqsniff_cal.signals import MIN_INSERT, adapter_position

HERE = Path(__file__).parent
REF = Path(os.environ.get("SEQSNIFF_REF", "/data/davsean/seqsniff-ref"))
CACHE = Path(os.environ["SEQSNIFF_CACHE"])


def cut(gene: str, scale: int, min_seqs: int) -> np.ndarray:
    z = np.load(REF / f"silva_{gene}_s8.npz")
    keep = (z["vals"] < np.uint64((1 << 64) // scale)) & (z["counts"] >= min_seqs)
    return z["vals"][keep]


REFS = {}
for s in (16, 32):
    ssu = cut("SSU", s, 5)
    lsu = np.setdiff1d(cut("LSU", s, 5), cut("SSU", s, 1), assume_unique=True)
    REFS[("SSU", s)] = ssu
    REFS[("LSUonly", s)] = lsu


def one(run: str) -> list[dict]:
    seqs = []
    for r in local_fastq(CACHE / f"{run}.sra1.3000.fq.gz"):
        p = adapter_position(r.seq)
        s = r.seq[:p] if p >= 0 else r.seq
        if len(s) >= MIN_INSERT:
            seqs.append(Read("", s[:300], ""))
    return [{"run_accession": run, "ref": g, "scale": s,
             "frac": round(float(np.mean(rrna_read_flags(seqs, ref, s))), 4) if seqs else None}
            for (g, s), ref in REFS.items()]


if __name__ == "__main__":
    for (g, s), r in REFS.items():
        print(g, s, len(r), round(len(r) * 8 / 1e6, 2), "MB")
    lab = pl.read_csv(HERE / "../../../benchmark/labels.tsv", separator="\t", infer_schema_length=None)
    runs = [r for r in lab["run_accession"] if (CACHE / f"{r}.sra1.3000.fq.gz").exists()]
    with cf.ProcessPoolExecutor(16) as ex:
        rows = [x for xs in ex.map(one, runs, chunksize=4) for x in xs]
    fr = pl.DataFrame(rows).join(lab.select("run_accession", "study_accession", "assay", "target", "split",
                                            "ena_instrument_platform"), on="run_accession")
    fr.write_csv(HERE / "rrna_final.tsv", separator="\t")
    summ = (fr.with_columns(grp=pl.when(pl.col("assay") == "amplicon").then(pl.format("amplicon {}", pl.col("target").str.split(" ").list.first())).otherwise(pl.col("assay")))
            .group_by("ref", "scale", "grp").agg(pl.len().alias("runs"), pl.col("frac").quantile(0.05).alias("q05"),
                                                 pl.col("frac").median().alias("med"), pl.col("frac").quantile(0.95).alias("q95"))
            .sort("ref", "scale", "grp"))
    summ.write_csv(HERE / "summary_final.tsv", separator="\t")
    with pl.Config(tbl_rows=100):
        print(summ)
