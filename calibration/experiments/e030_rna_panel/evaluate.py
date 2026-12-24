# /// script
# requires-python = ">=3.12"
# dependencies = ["polars>=1", "numpy", "scikit-learn>=1.5"]
# ///
"""Score a proposal with each study held out in turn.  uv run evaluate.py PROPOSAL.py [new_features.tsv]

PROPOSAL.py defines fit(rows) -> predict, where rows is a list of dicts (dev.tsv columns, plus
any columns of new_features.tsv, keyed by run_accession) and predict(row) returns a verdict.
Choose anything data-driven inside fit: it never sees the held-out study. Rows given to
predict have no `assay`, `study`, `rule_verdict` or `run_accession`.
"""
import importlib.util, sys
from collections import Counter, defaultdict
from pathlib import Path
import polars as pl

HERE = Path(__file__).resolve().parent
d = pl.read_csv(HERE / "dev.tsv", separator="\t", infer_schema_length=None)
if len(sys.argv) > 2:
    x = pl.read_csv(sys.argv[2], separator="\t", infer_schema_length=None)
    miss = d.join(x, on="run_accession", how="anti").height
    print(f"new features: {x.columns[1:]}; missing for {miss} runs")
    d = d.join(x, on="run_accession", how="left")
spec = importlib.util.spec_from_file_location("p", sys.argv[1]); p = importlib.util.module_from_spec(spec); spec.loader.exec_module(p)
rows = d.to_dicts(); studies = sorted({r["study"] for r in rows}); out = []
HIDE = {"assay", "study", "rule_verdict", "run_accession"}
for s in studies:
    predict = p.fit([r for r in rows if r["study"] != s])
    out += [(r, predict({k: v for k, v in r.items() if k not in HIDE})) for r in rows if r["study"] == s]
RNA = "metatranscriptome"
def rate(c, num): return f"{num}/{c} ({num / c:.3f})" if c else "-"
print("accuracy", rate(len(out), sum(q == r["assay"] for r, q in out)), "| shipped rule", rate(len(out), sum(r["rule_verdict"] == r["assay"] for r, _ in out)))
for a in sorted({r["assay"] for r, _ in out}):
    k = [(r, q) for r, q in out if r["assay"] == a]
    print(f"  recall {a:18s} {rate(len(k), sum(q == a for _, q in k)):20s} shipped rule {rate(len(k), sum(r['rule_verdict'] == a for r, _ in k))}")
fp = [(r, q) for r, q in out if q == RNA and r["assay"] != RNA]; fp0 = [r for r, _ in out if r["rule_verdict"] == RNA and r["assay"] != RNA]
print(f"false RNA calls: {len(fp)} runs in {len({r['study'] for r, _ in fp})} studies | shipped rule {len(fp0)} in {len({r['study'] for r in fp0})}")
m = defaultdict(list)
for r, q in out:
    if r["assay"] == RNA: m[r["study"]].append((q == RNA, r["rule_verdict"] == RNA))
print("mean RNA recall per study", round(sum(sum(a for a, _ in v) / len(v) for v in m.values()) / len(m), 3), "| shipped rule", round(sum(sum(b for _, b in v) / len(v) for v in m.values()) / len(m), 3))
print("studies whose score changed (study, true class, runs, shipped rule right, proposal right):")
for s in studies:
    k = [(r, q) for r, q in out if r["study"] == s]
    a, b = sum(r["rule_verdict"] == r["assay"] for r, _ in k), sum(q == r["assay"] for r, q in k)
    if a != b: print(f"  {s} {dict(Counter(r['assay'] for r, _ in k))} {a} -> {b}")
