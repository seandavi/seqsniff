"""E037: score the alignment calls against the benchmark's labels, then seqsniff on the same runs.

  score.py calls.tsv truth.tsv FEATURES.tsv    (run from calibration/; writes scored.tsv here)"""
import random
import sys
from pathlib import Path

import polars as pl

from seqsniff_cal.decide import decide, load_thresholds

HERE, T = Path(__file__).parent, load_thresholds()


def read(p: str) -> pl.DataFrame:
    return pl.read_csv(p, separator="\t", infer_schema_length=None)


def ci(d: pl.DataFrame) -> str:
    by = [g["hit"].to_list() for _, g in d.sort("run").group_by("study_accession", maintain_order=True)]
    if len(by) < 10 or all(all(x) for x in by):
        return f"{len(by)} studies, no interval"
    rng, m = random.Random(37), []
    for _ in range(2000):
        x = [v for _ in by for v in rng.choice(by)]
        m.append(sum(x) / len(x))
    m.sort()
    return f"{len(by)} studies, {m[50]:.3f}-{m[1949]:.3f}"


truth = read(sys.argv[2]).rename({"run_accession": "run"})
d = truth.join(read(sys.argv[1]), on="run", how="left").with_columns(pl.col("call").fill_null("missing"))
f = read(sys.argv[3]).filter(pl.col("run_accession").is_in(d["run"].to_list()))
v = {r["run_accession"]: decide({k: x for k, x in r.items() if x is not None}, T, r["ena_read_count"])["verdict"]
     for r in f.iter_rows(named=True)}
d = d.with_columns(seqsniff=pl.col("run").replace_strict(v))
d.write_csv(HERE / "scored.tsv", separator="\t")
pl.Config.set_tbl_rows(60)
pl.Config.set_tbl_hide_dataframe_shape(True)
print(d.group_by("assay", "call").len().pivot("call", index="assay", values="len").fill_null(0))
print(d.group_by("rule", "call", "assay").len().sort("rule", "assay"))
OPEN = ["undetermined", "missing", "error"]
print("class | truly this | settled | called this | right among calls (precision) | found (recall)")
for c in ("amplicon", "shotgun", "metatranscriptome"):
    t, called = d.filter(pl.col("assay") == c), d.filter(pl.col("call") == c)
    p = called.with_columns(hit=pl.col("assay") == c)
    print(c, "|", t.height, "|", t.filter(~pl.col("call").is_in(OPEN)).height, "|", called.height, "|", int(p["hit"].sum()),
          f"{p['hit'].mean():.3f} ({ci(p)})", "|", t.filter(pl.col("call") == c).height, f"{(t['call'] == c).mean():.3f}")
for who in ("call", "seqsniff"):
    s = d.filter(~pl.col(who).is_in(OPEN))
    print(who, "settled", s.height, "right", int((s[who] == s["assay"]).sum()), f"{(s[who] == s['assay']).mean():.3f}")
print("seqsniff:", d.group_by("assay", "seqsniff").len().sort("assay", "len").rows())
both = d.filter(~pl.col("call").is_in(OPEN))
print("both settled: agree", both.filter(pl.col("call") == pl.col("seqsniff")).height, "of", both.height,
      "| right when they agree", both.filter((pl.col("call") == pl.col("seqsniff")) & (pl.col("call") == pl.col("assay"))).height)
pl.Config.set_tbl_cols(30)
pl.Config.set_tbl_width_chars(250)
print(d.filter((pl.col("call") != pl.col("assay"))).select("run", "study_accession", "assay", "call", "rule", "seqsniff", "host", "rrna", "ssu", "lsu", "plus", "start2", "breadth", "host_reads", "spliced", "introns", "pile").sort("assay", "call"))
