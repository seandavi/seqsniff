"""E024: a `host-dominated` gate (#47). Can a small embedded sketch tell when a run is
mostly human, and are verdicts on such runs worth anything?

1. Truth: the first 3,000 reads of each run (adapter-trimmed, >= 30 bp, first 300 bases)
   mapped to T2T-CHM13 with minimap2 -x sr -c; a read is human if one alignment covers
   >= 80% of it at >= 90% identity (as E009).
2. Estimate: E009's sketch of CHM13 minus every SILVA SSU/LSU k-mer, at scales 1/2000 and
   1/4000. The share of a run's sketched read k-mers found in it (`hit_frac`).
3. Runs:
   - a calibration set of corpus candidates outside the benchmark, spread over body sites
     (at most 5 runs per study), to choose the gate; and
   - every benchmark run, to see how verdicts fare by host fraction. Batch 2 informed
     this work (E023), so it isn't clean here; batch 3 measures.
Usage (from calibration/): SEQSNIFF_CACHE=... uv run python experiments/e024_host_gate/run.py \
    CHM13_MMI SKETCH_S500 MINIMAP2
Writes calibration.tsv, benchmark.tsv.
"""

import os
import subprocess
import sys
import zlib
from pathlib import Path

import numpy as np
import polars as pl

from seqsniff_cal.reads import local_fastq
from seqsniff_cal.rrna import canonical_kmers, splitmix64
from seqsniff_cal.signals import MIN_INSERT, adapter_position

HERE = Path(__file__).parent
mmi, sketch_path, minimap2 = sys.argv[1], Path(sys.argv[2]), sys.argv[3]
CACHE = Path(os.environ["SEQSNIFF_CACHE"])
TMP = Path(os.environ.get("TMPDIR", "/tmp")) / "e024"
TMP.mkdir(parents=True, exist_ok=True)
SCALES = [2000, 4000]
SITES = [
    "blood_tissue",
    "respiratory_lower",
    "nasal_nasopharyngeal",
    "oral",
    "vaginal_urogenital",
    "skin",
    "gut_stool",
]
PER_SITE, PER_STUDY = 350, 5


def cached(run: str) -> Path | None:
    for name in (f"{run}.sra1.3000.fq.gz", f"{run}.sra1.10000.fq.gz", f"{run}.ena.10000.fq.gz"):
        if (CACHE / name).exists():
            return CACHE / name
    return None


def informative(path: Path) -> list[str]:
    out = []
    for r in local_fastq(path, 3000):
        s = r.seq.upper()
        p = adapter_position(s)
        s = s[:p] if p >= 0 else s
        if len(s) >= MIN_INSERT:
            out.append(s[:300])
    return out


# Runs: calibration (corpus candidates by body site) and the benchmark.
bench = pl.read_csv(
    HERE / "../../../benchmark/features.tsv", separator="\t", infer_schema_length=None
)
cand = pl.read_csv(HERE / "../e013_corpus/candidates.tsv", separator="\t", infer_schema_length=0)
sites = (
    pl.read_parquet("/data/davsean/seqsniff-corpus/olm/catalog_studies.parquet")
    .filter(pl.col("release_retired").is_null())
    .select("study_accession", "body_site_primary")
    .unique("study_accession")
)
cand = (
    cand.join(sites, on="study_accession", how="left")
    .filter(
        pl.col("body_site_primary").is_in(SITES)
        & ~pl.col("run_accession").is_in(bench["run_accession"].implode())
    )
    .with_columns(
        h=pl.col("run_accession").map_elements(
            lambda s: zlib.crc32(s.encode()), return_dtype=pl.Int64
        )
    )
    .sort("h")
    .group_by("study_accession", maintain_order=True)
    .head(PER_STUDY)
    .group_by("body_site_primary", maintain_order=True)
    .head(PER_SITE)
)
cand = cand.with_columns(
    path=pl.col("run_accession").map_elements(
        lambda r: str(cached(r) or ""), return_dtype=pl.String
    )
).filter(pl.col("path") != "")
runs = {
    "calibration": cand.select(
        "run_accession", "study_accession", "body_site_primary", "verdict", "path"
    ),
    "benchmark": bench.select(
        "run_accession", "study_accession", "assay", "split", "verified"
    ).with_columns(
        path=pl.col("run_accession").map_elements(
            lambda r: str(cached(r) or ""), return_dtype=pl.String
        )
    ),
}

sk = np.fromfile(sketch_path, dtype="<u8")
silva = Path("/data/davsean/seqsniff-ref")
for gene in ("SSU", "LSU"):  # as E009: universally conserved rRNA k-mers aren't human evidence
    z = np.load(silva / f"silva_{gene}_s8.npz")
    sk = sk[~np.isin(sk, z["vals"][z["vals"] < np.uint64((1 << 64) // 500)])]

for name, df in runs.items():
    out = HERE / f"{name}.tsv"
    if out.exists():
        continue
    reads = {r["run_accession"]: informative(Path(r["path"])) for r in df.to_dicts() if r["path"]}
    fq = TMP / f"{name}.fq"
    with fq.open("w") as fh:
        for run, seqs in reads.items():
            for i, s in enumerate(seqs):
                fh.write(f"@{run}:{i}\n{s}\n+\n{'I' * len(s)}\n")
    paf = TMP / f"{name}.paf"
    subprocess.run(
        [minimap2, "-x", "sr", "-c", "-t", "32", "--secondary=no", "-o", str(paf), mmi, str(fq)],
        check=True,
        stderr=subprocess.DEVNULL,
    )
    human = set()
    with paf.open() as fh:
        for line in fh:
            x = line.split("\t")
            qlen, qs, qe, match, alen = int(x[1]), int(x[2]), int(x[3]), int(x[9]), int(x[10])
            if (qe - qs) >= 0.8 * qlen and match >= 0.9 * alen:
                human.add(x[0])
    rows = []
    for run, seqs in reads.items():
        if not seqs:
            continue
        h = np.concatenate([splitmix64(canonical_kmers(s.encode())) for s in seqs])
        row = {
            "run_accession": run,
            "reads": len(seqs),
            "mapped_human_frac": round(
                sum(f"{run}:{i}" in human for i in range(len(seqs))) / len(seqs), 4
            ),
        }
        for sc in SCALES:
            lim = np.uint64((1 << 64) // sc)
            hs, ref = h[h < lim], sk[sk < lim]
            pos = np.searchsorted(ref, hs)
            hit = (pos < len(ref)) & (ref[np.minimum(pos, len(ref) - 1)] == hs)
            row[f"kmers_s{sc}"], row[f"hit_frac_s{sc}"] = (
                int(len(hs)),
                round(float(hit.mean()) if len(hs) else 0.0, 4),
            )
        rows.append(row)
    pl.DataFrame(rows).join(df.drop("path"), on="run_accession").write_csv(out, separator="\t")
    print(name, len(rows), "runs", flush=True)
