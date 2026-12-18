"""E001: does the packaged reader/signal code reproduce the 2026-12-10 prototype features?

Re-probes a stratified sample of seed runs (6 per study x label) and compares features.
Usage: uv run python experiments/e001_seed_reproduction/run.py
"""

import json
from pathlib import Path

import polars as pl

from seqsniff_cal.cli import main as cli

HERE = Path(__file__).parent
seed = pl.read_csv(
    HERE / "../../seed/2026-12-10_probe.tsv", separator="\t", infer_schema_length=None
)
sample = seed.filter(pl.col("probe_error").is_null()).filter(
    pl.int_range(pl.len()).shuffle(seed=1).over("study_accession", "library_strategy") < 6
)
out = HERE / "reprobe.tsv"
todo = sample["run_accession"].to_list()
done = pl.DataFrame()
if out.exists():  # resume: keep successful rows, re-probe the rest
    done = pl.read_csv(out, separator="\t", infer_schema_length=None).filter(
        pl.col("probe_error").is_null()
    )
    todo = [r for r in todo if r not in set(done["run_accession"])]
if todo:
    tmp = HERE / "reprobe.partial.tsv"
    cli(["probe", *todo, "--features", "v0", "-j", "3", "-o", str(tmp)])
    done = pl.concat(
        [done, pl.read_csv(tmp, separator="\t", infer_schema_length=None)], how="diagonal_relaxed"
    )
    tmp.unlink()
    done.write_csv(out, separator="\t")
new = done.filter(pl.col("probe_error").is_null()) if "probe_error" in done.columns else done
print(f"{new.height}/{sample.height} runs probed successfully")

old = sample.with_columns(
    pl.col("primer_hits")
    .map_elements(lambda s: json.loads(s).get("515F", 0.0), pl.Float64)
    .alias("p515_old"),
    pl.col("primer_hits")
    .map_elements(lambda s: json.loads(s).get("341F", 0.0), pl.Float64)
    .alias("p341_old"),
)
j = old.join(new, on="run_accession", suffix="_new")
cols = [
    ("read_len_median", "read_len_median_new"),
    ("top10_prefix_frac", "top10_prefix_frac_new"),
    ("uniq20_frac", "uniq20_frac_new"),
    ("p515_old", "primer_515F"),
    ("p341_old", "primer_341F"),
]
summary = pl.DataFrame(
    {
        "feature": [a for a, _ in cols],
        "runs": [j.height] * len(cols),
        "identical": [int((j[a] == j[b]).sum()) for a, b in cols],
        "max_abs_diff": [float((j[a] - j[b]).abs().max()) for a, b in cols],  # type: ignore[arg-type]
    }
)
print(summary)
summary.write_csv(HERE / "summary.tsv", separator="\t")
diff = j.filter(pl.any_horizontal([(pl.col(a) != pl.col(b)) for a, b in cols]))
print(diff.select("run_accession", "study_accession", *[c for ab in cols for c in ab]))
