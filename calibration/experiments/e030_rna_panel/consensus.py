# /// script
# requires-python = ">=3.12"
# dependencies = ["polars>=1"]
# ///
"""Post hoc: rescue shotgun -> RNA only where both proposals say RNA; veto as each proposes. Exploratory."""
import importlib.util, sys
from pathlib import Path
import polars as pl
P = Path("/data/davsean/seqsniff-rna-panel"); sys.path.insert(0, str(P / "shared"))
def load(n, p):
    s = importlib.util.spec_from_file_location(n, p); m = importlib.util.module_from_spec(s); s.loader.exec_module(m); return m
RNA = "metatranscriptome"
def both(s, a, f): return RNA if s == "shotgun" and a == RNA and f == RNA else s
def both_veto(s, a, f): return "shotgun" if s == RNA and a == f == "shotgun" else both(s, a, f)
def any_(s, a, f): return RNA if s == "shotgun" and RNA in (a, f) else s
R = {"shipped": lambda s, a, f: s, "astra": lambda s, a, f: a, "fable": lambda s, a, f: f, "both rescue": both, "both rescue+veto": both_veto, "either rescues": any_}
o = pl.read_csv(P / "judge/frozen.tsv", separator="\t", infer_schema_length=None).to_dicts()
dev = pl.read_csv(P / "shared/dev.tsv", separator="\t", infer_schema_length=None)
for m in ("astra", "fable"): dev = dev.join(pl.read_csv(P / m / "new_features.tsv", separator="\t", infer_schema_length=None), on="run_accession")
D = dev.to_dicts(); pa, pf = load("a", P / "astra/proposal.py"), load("f", P / "fable/proposal.py"); ds = []
for s in sorted({r["study"] for r in D}):
    tr = [r for r in D if r["study"] != s]; a, f = pa.fit(tr), pf.fit(tr)
    ds += [{"set": "dev (held out)", "study": s, "assay": r["assay"], "shipped": r["rule_verdict"], "astra": a(r), "fable": f(r)} for r in D if r["study"] == s]
o = ds + [r | {"set": "batches 3+4"} if r["set"] != "fresh" else r for r in o]
for s in ("dev (held out)", "batches 3+4", "fresh"):
    q = [r for r in o if r["set"] == s]; n = sum(r["assay"] == RNA for r in q); print("\n" + s, len(q), "runs,", n, "RNA")
    for k, fn in R.items():
        v = [(r, fn(r["shipped"], r["astra"], r["fable"])) for r in q]; fp = [r for r, x in v if x == RNA and r["assay"] != RNA]
        st = {}
        for r, x in v:
            if r["assay"] == RNA: st.setdefault(r["study"], []).append(x == RNA)
        print(f"  {k:17s} RNA {sum(x == RNA for r, x in v if r['assay'] == RNA)}/{n}  per-study {sum(sum(z)/len(z) for z in st.values())/len(st):.3f}  false RNA {len(fp)} in {len({r['study'] for r in fp})}  accuracy {sum(x == r['assay'] for r, x in v)/len(q):.3f}")
d = pl.read_csv(P / "judge/frozen.tsv", separator="\t", infer_schema_length=None)
print(d.filter(pl.col("study").is_in(["PRJNA1096733", "PRJNA1013552", "PRJEB82667", "PRJNA1264467", "PRJNA863388", "PRJNA1100419", "PRJNA1192962", "PRJNA777442"])).group_by("study", "assay").agg(pl.len(), *[pl.col(c).median().round(3) for c in ("hexamer_gc_delta", "hexamer_score", "palindrome9", "host_rrna_floor", "euk_srna_frac")]).sort("assay"))
