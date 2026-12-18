"""Derive the synDNA spike-in k-mer set (E008).

The synDNA sequences (Zaramela et al. 2022) were not available in machine-readable form,
so the set is derived from three pure synDNA-pool libraries of PRJNA870099
(SRR21104547, SRR21104544, SRR21104540): canonical 21-mers seen in at least 20 reads
of 120,000, minus PhiX, minus any k-mer seen in the first 3,000 reads of train-split benchmark
runs from other studies (adapter, primer-dimer and contaminant k-mers).
Usage: uv run python scripts/build_syndna_reference.py POOL_FASTQ_DIR CACHE_DIR ../reference
"""

import gzip
import sys
from collections import Counter
from pathlib import Path

import numpy as np
import polars as pl

from seqsniff_cal.reads import local_fastq
from seqsniff_cal.rrna import canonical_kmers
from seqsniff_cal.signals import MIN_INSERT, adapter_position

pools, cache, out = Path(sys.argv[1]), Path(sys.argv[2]), Path(sys.argv[3])


def trimmed(seq: str) -> str:
    p = adapter_position(seq)
    return seq[:p] if p >= 0 else seq


cnt: Counter[int] = Counter()
for run in ("SRR21104547", "SRR21104544", "SRR21104540"):
    with gzip.open(pools / f"{run}.fq.gz", "rt") as fh:
        for i, line in enumerate(fh):
            if i % 4 == 1 and len(s := trimmed(line.strip())) >= MIN_INSERT:
                cnt.update(set(canonical_kmers(s.encode()).tolist()))
phix = np.fromfile(out / "phix174_k21.u64", dtype="<u8")
cand = np.array(sorted(k for k, c in cnt.items() if c >= 20), dtype=np.uint64)
cand = cand[~np.isin(cand, phix)]
print("candidates", len(cand))

lab = pl.read_csv(
    Path(__file__).resolve().parents[2] / "benchmark/labels.tsv",
    separator="\t",
    infer_schema_length=None,
)
seen = np.zeros(len(cand), dtype=bool)
# Train split only, so the held-out split can measure false positives (E008).
other = lab.filter((pl.col("study_accession") != "PRJNA870099") & (pl.col("split") == "train"))
for run in other["run_accession"]:
    f = cache / f"{run}.sra1.3000.fq.gz"
    if not f.exists():
        continue
    km = np.unique(
        np.concatenate(
            [canonical_kmers(trimmed(r.seq).encode()) for r in local_fastq(f)]
            or [np.empty(0, np.uint64)]
        )
    )
    seen |= np.isin(cand, km)
keep = cand[~seen]
print("seen elsewhere", int(seen.sum()), "kept", len(keep))
keep.astype("<u8").tofile(out / "syndna_k21_derived.u64")
