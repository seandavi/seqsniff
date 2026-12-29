"""E041: pick 300 studies, one run each. key.tsv (strata, verdicts, halves) stays outside git.  pick.py RUN_DIR"""

import hashlib
import sys
from pathlib import Path

import polars as pl

HERE, D = Path(__file__).resolve().parent, Path(sys.argv[1])
PLAN = {"changed_lsu": 35, "changed_mixed": 35, "changed_rna_label": 20, "amp_called_rna": 25, "amp_called_mixed": 20, "amp_called_shotgun": 30,
        "shotgun": 35, "amp_16s": 15, "amp_other": 20, "rna_called_rna": 15, "rna_called_shotgun": 15, "dna_called_rna": 10,
        "rna_called_amp": 10, "wgs_called_amp": 10, "other_mixed": 5}


def h(salt: str, s: str) -> str:
    return hashlib.md5(f"{salt}{s}".encode()).hexdigest()


paper = pl.read_csv(D / "pmc_counts.tsv", separator="\t").filter(pl.col("papers") >= 1)["accession"]
used = set(pl.read_csv(HERE / "../../../benchmark/candidates.tsv", separator="\t")["study"])
d = pl.read_parquet(D / "frame.parquet").filter(pl.col("bioproject").is_in(paper.to_list()))
size = d.group_by("stratum").agg(stratum_runs=pl.len(), stratum_studies=pl.col("bioproject").n_unique())
assert set(size["stratum"]) == set(PLAN) and sum(PLAN.values()) == 300
rows = []
for s in size.sort("stratum_studies")["stratum"]:
    x = d.filter(pl.col("stratum") == s)
    ids = [i for i in sorted(x["bioproject"].unique(), key=lambda i: h("e041", i)) if i not in used][: PLAN[s]]
    used |= set(ids)
    for n, i in enumerate(ids):
        runs = x.filter(pl.col("bioproject") == i)
        run = min(runs["run_accession"], key=lambda r: h("e041run", r))
        rows.append({"half": ("development", "locked")[n % 2], "study_runs_in_stratum": runs.height} | runs.filter(pl.col("run_accession") == run).row(0, named=True))
k = pl.DataFrame(rows, infer_schema_length=None).join(size, on="stratum")
assert k.height == 300 == k["bioproject"].n_unique()
k.write_csv(D / "key.tsv", separator="\t")
p = k.with_columns(o=pl.col("bioproject").map_elements(lambda s: h("shuffle", s), pl.String)).sort("o").select(study_accession="bioproject", run_accession="run_accession")
p.write_csv(HERE / "picked.tsv", separator="\t")
(D / "picked_studies.txt").write_text("\n".join(p["study_accession"]) + "\n")
print(k.group_by("stratum", "half").len().sort("stratum", "half").rows())
