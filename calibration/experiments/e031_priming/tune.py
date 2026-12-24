"""E031: the plateau the priming cutoffs were taken from. Development data only (batches 1-4).

  tune.py SLICES.tsv    (seqsniff 0.2.2 --slices --adaptive-reads 0 on the cached benchmark reads)
"""
import sys, polars as pl, numpy as np
from pathlib import Path
from collections import defaultdict
R=Path(__file__).resolve().parents[3]; E=R/"calibration/experiments"; sys.path[:0]=[str(E/"e030_rna_panel")]
import from_counts as fc
s=pl.read_csv(sys.argv[1],separator="\t",infer_schema_length=0).filter(pl.col("slice")=="head")
P={}
for r in s.iter_rows(named=True):
    run=Path(r["run_accession"]).name.split(".")[0]
    P[run]=(fc.gc_delta_and_palindrome(r["start_counts_distinct"]) if r["start_counts"] else (0.,0.))+(fc.hexamer_score(r["start_counts"]) if r["start_counts"] else 0.,)
f=pl.read_csv(R/"benchmark/features.tsv",separator="\t",infer_schema_length=None)
rule=pl.concat([pl.read_csv(E/"e025_batch3/verdicts.tsv",separator="\t",infer_schema_length=None).select("run_accession","verdict"),pl.read_csv(E/"e027_vertebrates/runs.tsv",separator="\t",infer_schema_length=None).select("run_accession","verdict")])
f=f.join(rule,on="run_accession")
rows=[dict(run=r["run_accession"],study=r["study_accession"],y=r["assay"],v=r["verdict"],plat=r["ena_instrument_platform"],gc=P[r["run_accession"]][0],pal=P[r["run_accession"]][1],hx=P[r["run_accession"]][2],leader=r["anchor_frac"] is not None and r["anchor_frac"]>=.01 and 0<=(r["anchor_downstream_frac"] if r["anchor_downstream_frac"] is not None else -1)<.05) for r in f.to_dicts()]
RNA="metatranscriptome"; sh=[r for r in rows if r["v"]=="shotgun"]
tr=[r for r in sh if r["y"]==RNA]; te=[r for r in sh if r["y"]!=RNA]
print("called shotgun:",len(sh),"| truly RNA:",len(tr),"in",len({r['study'] for r in tr}),"studies | not RNA:",len(te),"in",len({r['study'] for r in te}))
def show(n,p):
    a=[r for r in tr if p(r)]; b=[r for r in te if p(r)]; print(f"  {n:42s} RNA rescued {len(a)} in {len({r['study'] for r in a})}  false {len(b)} in {len({r['study'] for r in b})} {sorted({r['study'] for r in b})[:5]}")
show("gc>=.056",lambda r:r["gc"]>=.056 and not r["leader"]); show("hx>=.40",lambda r:r["hx"]>=.40)
for g in (0,.01,.02,.03,.04,.056):
    for h in (.2,.25,.3,.35,.4): show(f"gc>={g} and hx>={h}",lambda r:r["gc"]>=g and r["hx"]>=h)
print("highest scores among non-RNA (by study, max hx where gc>0; and max gc where hx>.1):")
d=defaultdict(list)
for r in te: d[(r["study"],r["plat"])].append(r)
print(sorted([(round(max((r["hx"] for r in v if r["gc"]>0),default=0),2),k) for k,v in d.items()],reverse=True)[:8])
print(sorted([(round(max((r["gc"] for r in v if r["hx"]>.1),default=0),3),k) for k,v in d.items()],reverse=True)[:8])
print("RNA studies missed by the rule: median gc, hx, n")
d=defaultdict(list)
for r in tr: d[r["study"]].append(r)
for k,v in d.items(): print("  ",k,len(v),round(float(np.median([r["gc"] for r in v])),3),round(float(np.median([r["hx"] for r in v])),2))
