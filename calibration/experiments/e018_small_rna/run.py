"""E018: a second RNA signal from bacterial small RNAs that are always expressed (#18).

tmRNA, 6S RNA, RNase P RNA and the SRP RNA are single-copy genes, so in DNA they hold a
tiny share of reads (all four, about 1.5 kb of a ~4 Mb genome). They're among the most
abundant transcripts in a bacterial cell, and rRNA depletion leaves them in. If so, their
read share should separate RNA from DNA where LSU and strand can't: unstranded,
rRNA-depleted libraries.

Reference: the Rfam families below (FracMinHash, k=21, same hash as the rRNA
references), with homopolymer runs (8+) masked, because a first pass found poly-A/T
k-mers. A read counts if it hits the reference and is not an SSU or LSU rRNA read: 92% of
the first pass's RNase P class A hits in host-rich shotgun runs were SSU reads.
Usage (from calibration/): SEQSNIFF_CACHE=... uv run python experiments/e018_small_rna/run.py RFAM_DIR
Writes reference_sizes.tsv, per_run.tsv, by_assay.tsv, rule_grid.tsv and rule_changes.tsv.
"""

import concurrent.futures as cf
import multiprocessing as mp
import os
import re
import sys
from pathlib import Path

import numpy as np
import polars as pl

from seqsniff_cal.decide import decide, load_thresholds
from seqsniff_cal.reads import Read, local_fastq
from seqsniff_cal.rrna import iter_fasta, rrna_read_flags, sketch
from seqsniff_cal.signals import RRNA_PREFIX, default_rrna_refs

HERE = Path(__file__).parent
RFAM = Path(sys.argv[1])
CACHE = Path(os.environ["SEQSNIFF_CACHE"])
FAMILIES = {
    "tmRNA": "RF00023",
    "6S": "RF00013",
    "RNaseP_a": "RF00010",
    "RNaseP_b": "RF00011",
    "SRP": "RF00169",
}
SCALES = [4, 16]  # scale 2 gave the same counts as 4 in the first pass, at twice the size
HOMOPOLYMER = re.compile(rb"A{8,}|C{8,}|G{8,}|T{8,}|U{8,}")


def reference(rf: str, scale: int) -> np.ndarray:
    hs = [
        sketch(HOMOPOLYMER.sub(lambda m: b"N" * len(m.group()), s), scale)
        for s in iter_fasta(RFAM / f"{rf}.fa.gz")
    ]
    return np.unique(np.concatenate(hs))


refs = {(fam, s): reference(rf, s) for fam, rf in FAMILIES.items() for s in SCALES}
pl.DataFrame(
    [
        {"family": f, "scale": s, "hashes": len(v), "mb": round(len(v) * 8 / 1e6, 2)}
        for (f, s), v in refs.items()
    ]
).write_csv(HERE / "reference_sizes.tsv", separator="\t")
RRNA = default_rrna_refs()
feat = pl.read_csv(
    HERE / "../../../benchmark/features.tsv", separator="\t", infer_schema_length=None
)


def count(run: str) -> dict:
    reads = local_fastq(CACHE / f"{run}.sra1.3000.fq.gz", 3000)
    probe = [Read("", r.seq[:RRNA_PREFIX], "") for r in reads]
    rrna = np.zeros(len(reads), bool)
    for ref, scale in RRNA.values():
        rrna |= np.array(rrna_read_flags(probe, ref, scale), bool)
    out: dict = {"run_accession": run, "reads": len(reads)}
    for s in SCALES:
        anyhit = np.zeros(len(reads), bool)
        for fam in FAMILIES:
            fl = np.array(rrna_read_flags(reads, refs[(fam, s)], s), bool) & ~rrna
            out[f"{fam}_s{s}"] = int(fl.sum())
            anyhit |= fl
        out[f"srna_s{s}"] = int(anyhit.sum())
    return out


per = HERE / "per_run.tsv"
if not per.exists():
    with cf.ProcessPoolExecutor(32, mp_context=mp.get_context("fork")) as ex:
        rows = list(ex.map(count, feat["run_accession"].to_list(), chunksize=4))
    pl.DataFrame(rows).write_csv(per, separator="\t")
cnt = pl.read_csv(per, separator="\t")
d = feat.join(cnt, on="run_accession").with_columns(
    *[(pl.col(f"srna_s{s}") / pl.col("reads")).alias(f"srna_frac_s{s}") for s in SCALES]
)
by = (
    d.group_by("assay")
    .agg(
        pl.len(),
        *[
            pl.col(f"srna_frac_s{s}").quantile(q).alias(f"s{s}_q{int(q * 100)}")
            for s in SCALES
            for q in (0.05, 0.5, 0.95, 0.99)
        ],
    )
    .sort("assay")
)
by.write_csv(HERE / "by_assay.tsv", separator="\t")

# Candidate rule: a run the shipped rule calls shotgun is a metatranscriptome when its
# small-RNA share is at least t. Choose t on train only; report held-out.
T = load_thresholds()
rows = d.to_dicts()
base = {}
for r in rows:
    rc = r.get("ena_read_count")
    base[r["run_accession"]] = decide(r, T, int(rc) if rc not in (None, "") else None)["verdict"]
grid, changes = [], []
for s in SCALES:
    for t in [0.002, 0.003, 0.005, 0.0075, 0.01, 0.015, 0.02, 1.0]:
        ok = {"train": 0, "heldout": 0}
        for r in rows:
            v = base[r["run_accession"]]
            if v == "shotgun" and r[f"srna_frac_s{s}"] >= t:
                v = "metatranscriptome"
                if t < 1:
                    changes.append(
                        {
                            "scale": s,
                            "t": t,
                            "run_accession": r["run_accession"],
                            "study_accession": r["study_accession"],
                            "split": r["split"],
                            "assay": r["assay"],
                            "srna_frac": r[f"srna_frac_s{s}"],
                        }
                    )
            ok[r["split"]] += v == r["assay"]
        grid.append(
            {"scale": s, "t": t, "train_correct": ok["train"], "heldout_correct": ok["heldout"]}
        )
g = pl.DataFrame(grid)
g.write_csv(HERE / "rule_grid.tsv", separator="\t")
pl.DataFrame(changes).write_csv(HERE / "rule_changes.tsv", separator="\t")
with pl.Config(tbl_width_chars=250, tbl_cols=20, tbl_rows=40):
    print(
        pl.read_csv(HERE / "reference_sizes.tsv", separator="\t")
        .group_by("scale")
        .agg(pl.col("mb").sum())
    )
    print(by)
    print(g.sort("scale", "t"))
    print(
        d.filter(pl.col("assay") == "metatranscriptome")
        .group_by("study_accession", "split")
        .agg(
            pl.len(),
            pl.col("srna_frac_s4").median().alias("s4_med"),
            pl.col("srna_frac_s4").min().alias("s4_min"),
        )
    )
