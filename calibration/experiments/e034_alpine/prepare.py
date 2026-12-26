"""E034: the smoke-test chunk (runs the catalog scan has already done) and the shuffled scan order."""
import random
import sys
from pathlib import Path

import polars as pl

corpus, work = Path(sys.argv[1]), Path(sys.argv[2])
cat = corpus / "olm-2026-12-23-v0.2.1/chunks"
done = [p for p in sorted(cat.glob("*[0-9].tsv"))]
meta = pl.concat([pl.read_csv(p.with_name(p.name.replace(".tsv", ".meta.tsv")), separator="\t", infer_schema=False)
                  for p in done])
s = meta.sample(fraction=1, shuffle=True, seed=34)
smoke = pl.concat([s.group_by("instrument_platform").head(25),              # every platform, incl. SOLiD
                   s.group_by("library_strategy").head(15),
                   s.filter(pl.col("study_accession").is_in(["PRJEB80544", "ERP164822"])).head(20),
                   s.head(200)], how="diagonal").select(meta.columns).unique("run_accession", maintain_order=True)
smoke.write_csv(work / "smoke/chunks/00000.meta.tsv", separator="\t")
print(smoke.height, "smoke runs", dict(smoke["instrument_platform"].value_counts().iter_rows()))
order = [f"{part}/{p.name[:5]}" for part in ("vertebrates-v0.2.1", "vertebrates-amplicon-v0.2.1")
         for p in sorted((corpus / part / "chunks").glob("*.meta.tsv"))]
random.Random(34).shuffle(order)
(work / "order.txt").write_text("\n".join(order) + "\n")
print(len(order), "chunks to scan")
