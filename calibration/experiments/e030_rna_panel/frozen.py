# /// script
# requires-python = ">=3.12"
# dependencies = ["polars>=1", "numpy"]
# ///
"""Both proposals, frozen: cutoffs fitted on all dev runs, then one look at batches 3 and 4 and at
fable's 137 fresh ENA runs (archive labels; blind for astra, partly seen by fable)."""
import importlib.util, os, random, re, subprocess, sys
from collections import defaultdict
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
import polars as pl
P = Path("/data/davsean/seqsniff-rna-panel"); R = Path("/home/davsean/Documents/git/seqsniff")
sys.path[:0] = [str(P / "shared"), str(R / "calibration/src")]
def load(name, path):
    s = importlib.util.spec_from_file_location(name, path); m = importlib.util.module_from_spec(s); sys.modules[name] = m; s.loader.exec_module(m); return m
AF, FF = load("astra_features", P / "astra/features.py"), load("fable_features", P / "fable/features.py")
def feats(p):
    r = Path(p).name.split(".")[0]
    return {"run_accession": r} | dict(zip(AF.COLUMNS, AF.features(p))) | FF.features(p)
def base(p):  # shipped features for fable's fresh runs
    from seqsniff_cal.reads import parse_fastq
    from seqsniff_cal.signals import v1_features
    return {"run_accession": Path(p).name.split(".")[0]} | v1_features(parse_fastq(open(p).read().splitlines(), 3000))
if __name__ == "__main__":
    f = pl.read_csv(R / "benchmark/features.tsv", separator="\t", infer_schema_length=None)
    v = pl.col("verified").fill_null("")
    f = f.with_columns(set=pl.when(v.str.contains("E027 batch 4")).then(pl.lit("batch4")).when(v.str.contains("batch 3")).then(pl.lit("batch3")).otherwise(pl.lit("dev")))
    t = f.filter(pl.col("set") != "dev").rename({"study_accession": "study", "ena_read_count": "archive_read_count"})
    paths = [f"/data/davsean/seqsniff-cache/{r}.sra1.3000.fq.gz" for r in t["run_accession"]]
    fresh = [str(x) for x in sorted((P / "fable/ref/fresh/fq").glob("*.fq")) if x.stat().st_size]
    gz = []
    import gzip
    for x in fresh:
        g = P / "judge/reads" / (Path(x).name + ".gz")
        if not g.exists(): g.write_bytes(gzip.compress(Path(x).read_bytes(), 1))
        gz.append(str(g))
    with ProcessPoolExecutor(8) as ex:
        new = pl.DataFrame(list(ex.map(feats, paths + gz, chunksize=8)), infer_schema_length=None)
        fb = pl.DataFrame(list(ex.map(base, fresh, chunksize=4)), infer_schema_length=None)
    new.write_csv("new_features_all.tsv", separator="\t")
    lab = {l[0]: (l[1], l[2], int(l[7]) if l[7].isdigit() else None) for l in (x.rstrip("\n").split("\t") for x in open(P / "fable/ref/fresh/picked.tsv"))}
    frows = [r | {"study": lab[r["run_accession"]][0], "assay": lab[r["run_accession"]][1], "archive_read_count": lab[r["run_accession"]][2], "set": "fresh"} for r in fb.to_dicts()]
    N = {r["run_accession"]: r for r in new.to_dicts()}
    rows = [r | N[r["run_accession"]] for r in t.to_dicts() + frows]
    dev = pl.read_csv(P / "shared/dev.tsv", separator="\t", infer_schema_length=None)
    B = load("baseline_rule", P / "shared/baseline_rule.py"); pred = {"shipped": B.fit([])}
    for m in ("astra", "fable"):
        dd = dev.join(pl.read_csv(P / m / "new_features.tsv", separator="\t", infer_schema_length=None), on="run_accession").to_dicts()
        pred[m] = load(m + "_p", P / m / "proposal.py").fit(dd)
    RNA = "metatranscriptome"; out = []
    for r in rows: out.append({k: r[k] for k in ("run_accession", "study", "set", "assay")} | {m: p(r) for m, p in pred.items()} | {k: r[k] for k in ("rrna_lsu_frac", "srna_frac", "hexamer_gc_delta", "palindrome9", "host_rrna_floor", "ssu_flank_reads", "hexamer_score", "euk_srna_frac")})
    o = pl.DataFrame(out, infer_schema_length=None); o.write_csv("frozen.tsv", separator="\t")
    pl.Config.set_tbl_rows(80); pl.Config.set_tbl_width_chars(170)
    for s in ("batch3", "batch4", "fresh"):
        d = o.filter(pl.col("set") == s); rn, dn = d.filter(pl.col("assay") == RNA), d.filter(pl.col("assay") != RNA)
        print(f"\n{s}: {d.height} runs; RNA {rn.height} runs/{rn['study'].n_unique()} studies; other {dn.height}/{dn['study'].n_unique()}")
        for m in pred:
            fp = dn.filter(pl.col(m) == RNA)
            print(f"  {m:8s} accuracy {(d[m] == d['assay']).mean():.3f}  RNA {(rn[m] == RNA).sum()}/{rn.height}  false RNA {fp.height} in {fp['study'].n_unique()} studies  shotgun right {((d['assay'] == 'shotgun') & (d[m] == 'shotgun')).sum()}/{(d['assay'] == 'shotgun').sum()}")
    for m in ("astra", "fable"):
        c = o.filter((pl.col(m) != pl.col("shipped")) & (pl.col("set") != "fresh"))
        print(m, "changes:"); print(c.group_by("set", "study", "assay", "shipped", m).len().sort("set", "study"))
    d = o.filter(pl.col("set") != "fresh"); by = defaultdict(list)
    for r in d.to_dicts(): by[r["study"]].append(r)
    ids = sorted(by); g = random.Random(30)
    for m in ("astra", "fable"):
        z = sorted((lambda q: sum((r[m] == r["assay"]) - (r["shipped"] == r["assay"]) for r in q) / len(q))([r for _ in ids for r in by[g.choice(ids)]]) for _ in range(2000))
        print(f"batches 3+4: {m} - shipped = {(d[m] == d['assay']).mean() - (d['shipped'] == d['assay']).mean():+.3f} (95% CI {z[50]:+.3f} to {z[1949]:+.3f})")
