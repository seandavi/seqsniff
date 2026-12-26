"""E034 checks.
  analyze.py smoke ALPINE.tsv HERE.tsv        # same runs, same version, two places: every column
  analyze.py step LEVEL FETCH.tsv.gz...       # throughput while all tasks were running, failures, times
"""
import sys

import polars as pl

COLS = ["start", "end", "rc", "run", "message"]
PERMANENT = "item not found|Access denied"


def smoke(a: str, b: str) -> None:
    x, y = (pl.read_csv(p, separator="\t", infer_schema=False).fill_null("").sort("run_accession") for p in (a, b))
    assert x["run_accession"].equals(y["run_accession"]) and x.columns == y.columns
    ok = (x["error"] == "") & (y["error"] == "")
    print(f"{x.height} runs; read in both {ok.sum()}; errors {(x['error'] != '').sum()} vs {(y['error'] != '').sum()}")
    print("only one side failed:", x.filter((x["error"] == "") != (y["error"] == ""))["run_accession"].to_list())
    x, y = x.filter(ok), y.filter(ok)
    diff = {c: n for c in x.columns if (n := (x[c] != y[c]).sum())}
    print("verdicts that differ:", diff.get("verdict", 0), "| all differing columns:", diff or "none")


def step(level: str, files: list[str]) -> None:
    ds = [pl.read_csv(f, separator="\t", has_header=False, new_columns=COLS, quote_char=None,
                      schema_overrides=dict(zip(COLS, [pl.Float64, pl.Float64, pl.Int64, pl.String, pl.String],
                                                strict=True))) for f in files]
    lo, hi = max(d["start"].min() for d in ds), min(d["start"].max() for d in ds)  # all tasks busy
    d = pl.concat(ds).with_columns(secs=pl.col("end") - pl.col("start"),
                                   bad=(pl.col("rc") != 0) & ~pl.col("message").fill_null("").str.contains(PERMANENT))
    w = d.filter(pl.col("end").is_between(lo, hi) & (pl.col("rc") == 0))
    print(f"| {level} | {int(level) * 32} | {d['run'].n_unique()} | {(hi - lo) / 60:.1f} | {w.height / (hi - lo) * 60:.0f} "
          f"| {d['bad'].sum()} ({100 * d['bad'].mean():.2f}%) | {d['secs'].median():.1f} | {d['secs'].quantile(0.9):.1f} |")
    for m, n in d.filter("bad")["message"].str.slice(-160).value_counts(sort=True).head(5).iter_rows():
        print("   ", n, m)


if sys.argv[1] == "smoke":
    smoke(*sys.argv[2:])
else:
    step(sys.argv[2], sys.argv[3:])
