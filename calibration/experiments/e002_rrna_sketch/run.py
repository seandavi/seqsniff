"""E002: how small can the embedded rRNA k-mer sketch be and still separate classes?

Cuts SSU/LSU references from the scale-8 SILVA sketch counts (scripts/build_rrna_counts.py)
at several scales and min_seqs, then measures each benchmark run's rRNA read fraction
(adapter-trimmed informative reads, first 3,000 reads, NCBI cache).
Usage (from calibration/): SEQSNIFF_CACHE=... uv run python experiments/e002_rrna_sketch/run.py
"""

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
CONFIGS = [(s, m) for s in (16, 32, 64, 128) for m in (1, 2, 5)]


def cut(npz: Path, scale: int, min_seqs: int) -> np.ndarray:
    z = np.load(npz)
    keep = (z["vals"] < np.uint64((1 << 64) // scale)) & (z["counts"] >= min_seqs)
    return z["vals"][keep]


REFS = {
    (gene, s, m): cut(REF / f"silva_{gene}_s8.npz", s, m)
    for gene in ("SSU", "LSU")
    for s, m in CONFIGS
}


def one(run: str) -> list[dict]:
    reads = local_fastq(CACHE / f"{run}.sra1.3000.fq.gz")
    seqs = []
    for r in reads:
        p = adapter_position(r.seq)
        s = r.seq[:p] if p >= 0 else r.seq
        if len(s) >= MIN_INSERT:
            seqs.append(Read("", s[:300], ""))  # long reads: the first 300 bp decide
    out = []
    for (gene, s, m), ref in REFS.items():
        flags = rrna_read_flags(seqs, ref, s) if seqs else []
        out.append({"run_accession": run, "gene": gene, "scale": s, "min_seqs": m,
                    "frac": round(sum(flags) / len(flags), 4) if flags else None})
    return out


if __name__ == "__main__":
    sizes = pl.DataFrame([{"gene": g, "scale": s, "min_seqs": m, "kmers": len(r),
                           "mb": round(len(r) * 8 / 1e6, 2)} for (g, s, m), r in REFS.items()])
    sizes.write_csv(HERE / "reference_sizes.tsv", separator="\t")
    lab = pl.read_csv(HERE / "../../../benchmark/labels.tsv", separator="\t", infer_schema_length=None)
    runs = [r for r in lab["run_accession"] if (CACHE / f"{r}.sra1.3000.fq.gz").exists()]
    with cf.ProcessPoolExecutor(16) as ex:
        rows = [x for xs in ex.map(one, runs, chunksize=4) for x in xs]
    fr = pl.DataFrame(rows).join(lab.select("run_accession", "study_accession", "assay", "target", "split"), on="run_accession")
    fr.write_csv(HERE / "rrna_fractions.tsv", separator="\t")
    summ = (fr.filter(pl.col("split") == "train")
            .group_by("gene", "scale", "min_seqs", "assay")
            .agg(pl.col("frac").quantile(0.05).alias("q05"), pl.col("frac").median().alias("med"),
                 pl.col("frac").quantile(0.95).alias("q95"))
            .sort("gene", "scale", "min_seqs", "assay"))
    summ.write_csv(HERE / "summary_train.tsv", separator="\t")
    print(sizes)
    with pl.Config(tbl_rows=200):
        print(summ)
