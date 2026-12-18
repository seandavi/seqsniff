"""E009: a rough host (human) DNA fraction from an embedded FracMinHash sketch (issue #19).

1. For every shotgun, metatranscriptome and mixed benchmark run, take the informative
   (adapter-trimmed, >= 30 bp) reads of the first 3,000, as seqsniff does.
2. Baseline: map them to T2T-CHM13v2.0 with minimap2 -x sr -c (base-level alignment); a read is human if one
   alignment covers >= 80% of it at >= 90% identity.
3. Estimate: the share of sketched read k-mers (first 300 bases) found in a FracMinHash
   sketch of CHM13 minus every SILVA SSU/LSU k-mer, at scales 500-8000 (nested subsets of the scale-500 sketch), divided
   by a completeness factor fitted on the train split.
Usage (from calibration/): SEQSNIFF_CACHE=... uv run python experiments/e009_host/run.py \
    CHM13.mmi chm13_k21_s500.u64 MINIMAP2
"""

import subprocess
import sys
from pathlib import Path

import numpy as np
import polars as pl

from seqsniff_cal.reads import local_fastq
from seqsniff_cal.rrna import canonical_kmers, splitmix64
from seqsniff_cal.signals import MIN_INSERT, adapter_position

HERE = Path(__file__).parent
import os  # noqa: E402

CACHE = Path(os.environ["SEQSNIFF_CACHE"])
mmi, sketch_path, minimap2 = sys.argv[1], Path(sys.argv[2]), sys.argv[3]
SCALES = [500, 1000, 2000, 4000, 8000]

lab = pl.read_csv(
    HERE / "../../../benchmark/features.tsv", separator="\t", infer_schema_length=None
)
runs = lab.filter(
    pl.col("assay").is_in(["shotgun", "metatranscriptome", "mixed"])
    & (pl.col("informative_reads") >= 500)
)

# 1. Informative reads, as seqsniff sees them.
fq = HERE / "reads.fq"  # scratch; not committed
reads: dict[str, list[str]] = {}
with open(fq, "w") as fh:
    for run in runs["run_accession"]:
        seqs = []
        for r in local_fastq(CACHE / f"{run}.sra1.3000.fq.gz"):
            s = r.seq.upper()
            p = adapter_position(s)
            s = s[:p] if p >= 0 else s
            if len(s) >= MIN_INSERT:
                seqs.append(s)
        reads[run] = seqs
        fh.writelines(f"@{run}:{i}\n{s}\n+\n{'I' * len(s)}\n" for i, s in enumerate(seqs))

# 2. Baseline mapping.
paf = HERE / "reads.paf"
if not paf.exists():
    subprocess.run(
        [minimap2, "-x", "sr", "-c", "-t", "16", "--secondary=no", "-o", str(paf), mmi, str(fq)],
        check=True,
    )
human: set[str] = set()
for line in open(paf):
    q = line.split("\t")
    qlen, qs, qe, match, alen = int(q[1]), int(q[2]), int(q[3]), int(q[9]), int(q[10])
    if (qe - qs) >= 0.8 * qlen and match >= 0.9 * alen:
        human.add(q[0])

# 3. Sketch estimate at each scale.
sk500 = np.fromfile(sketch_path, dtype="<u8")
# Remove every k-mer that occurs in any SILVA SSU/LSU sequence: CHM13 carries the rDNA
# arrays, and universally conserved rRNA k-mers would count microbial rRNA as human.
silva_dir = sketch_path.parent.parent
for gene in ("SSU", "LSU"):
    z = np.load(silva_dir / f"silva_{gene}_s8.npz")
    sk500 = sk500[~np.isin(sk500, z["vals"][z["vals"] < np.uint64((1 << 64) // 500)])]

rows = []
for run, seqs in reads.items():
    h = np.concatenate([splitmix64(canonical_kmers(s[:300].encode())) for s in seqs])
    mapped = sum(f"{run}:{i}" in human for i in range(len(seqs))) / len(seqs)
    row = {"run_accession": run, "mapped_human_frac": round(mapped, 4)}
    for sc in SCALES:
        lim = np.uint64((1 << 64) // sc)
        hs = h[h < lim]
        ref = sk500[sk500 < lim]
        pos = np.searchsorted(ref, hs)
        hit = (pos < len(ref)) & (ref[np.minimum(pos, len(ref) - 1)] == hs)
        row[f"kmers_s{sc}"] = int(len(hs))
        row[f"hit_frac_s{sc}"] = round(float(hit.mean()) if len(hs) else 0.0, 4)
    rows.append(row)
df = pl.DataFrame(rows).join(
    runs.select("run_accession", "study_accession", "split", "assay"), on="run_accession"
)
df.write_csv(HERE / "host_estimates.tsv", separator="\t")
sizes = {sc: int((sk500 < np.uint64((1 << 64) // sc)).sum()) for sc in SCALES}

out = []
tr = df.filter(pl.col("split") == "train")
for sc in SCALES:
    x, y = tr[f"hit_frac_s{sc}"].to_numpy(), tr["mapped_human_frac"].to_numpy()
    c = float((x * y).sum() / (y * y).sum())  # completeness: hit_frac ~= c * mapped
    for split in ("train", "heldout"):
        s = df.filter(pl.col("split") == split)
        err = (s[f"hit_frac_s{sc}"].to_numpy() / c) - s["mapped_human_frac"].to_numpy()
        out.append(
            {
                "scale": sc,
                "sketch_mb": round(sizes[sc] * 8 / 1e6, 1),
                "completeness": round(c, 3),
                "split": split,
                "runs": s.height,
                "mae": round(float(np.abs(err).mean()), 4),
                "q95_abs_err": round(float(np.quantile(np.abs(err), 0.95)), 4),
                "max_abs_err": round(float(np.abs(err).max()), 4),
            }
        )
res = pl.DataFrame(out)
res.write_csv(HERE / "summary.tsv", separator="\t")
with pl.Config(tbl_rows=40):
    print(res)
    print(
        df.group_by("study_accession")
        .agg(
            pl.len(),
            pl.col("mapped_human_frac").median().alias("mapped_med"),
            pl.col("hit_frac_s2000").median().alias("hit2000_med"),
        )
        .sort("mapped_med")
    )
fq.unlink()
