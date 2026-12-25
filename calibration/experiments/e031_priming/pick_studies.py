"""E031: pick the studies to label for batch 5 (all held out). Archive metadata only.

  pick_studies.py strata SCOPE_DIR          adds BioProjects: SCOPE_DIR/batch5_strata.parquet
      then ../e027_vertebrates/pmc_counts.py on it, in cdsci-lake
  pick_studies.py pick SCOPE_DIR            writes picked_studies.tsv

Eligible: at least MIN_RUNS runs in the stratum, a PMC Open Access paper naming the BioProject, not in the
benchmark or its candidates, and not among the public studies the hexamer signature was
built or tried on (signature_studies.txt). CRC32 order, as in every batch.
"""

import sys
import zlib
from pathlib import Path

import duckdb
import polars as pl

HERE = Path(__file__).parent
ACC = "https://omicidx.cancerdatasci.org/data/latest/sra_accessions.parquet"
MIN_RUNS = 10
# rna: METATRANSCRIPTOMIC source only, because RNA-Seq filed under other sources is mostly
# host tissue or 16S (E027). The next three are what could fool the signal.
PLAN = [("rna", 26), ("enzymatic", 10), ("long_read", 8), ("amplified_dna", 8), ("background", 12)]

mode, scope = sys.argv[1], Path(sys.argv[2])
if mode == "strata":
    con = duckdb.connect()
    con.execute("load httpfs; set secret_directory='/data/davsean/tmp/nosecrets'")
    con.execute(f"""copy (select r.* exclude (prot), x.bioproject from '{scope}/batch5_runs.parquet' r join
        (select accession, any_value(bioproject) bioproject from '{ACC}' where type = 'STUDY' group by 1) x
        on x.accession = r.study where x.bioproject is not null and stratum is not null
          and (stratum <> 'rna' or src = 'METATRANSCRIPTOMIC')) to '{scope}/batch5_strata.parquet' (format parquet)""")
    sys.exit()
r = pl.read_parquet(scope / "batch5_strata.parquet")
paper = set(pl.read_csv(scope / "batch5_pmc_counts.tsv", separator="\t").filter(pl.col("papers") >= 1)["accession"])
used = set(pl.read_csv(HERE / "../../../benchmark/candidates.tsv", separator="\t")["study"])
used |= set((HERE / "signature_studies.txt").read_text().split())
n = r.group_by("stratum", "bioproject").len().filter(pl.col("len") >= MIN_RUNS)
rows = []
for stratum, k in PLAN:
    ok = sorted((s for s in n.filter(pl.col("stratum") == stratum)["bioproject"] if s in paper and s not in used),
                key=lambda s: zlib.crc32(s.encode()))
    for s in ok[:k]:
        used.add(s)
        rows.append({"study": s, "stratum": stratum, "eligible_in_stratum": len(ok)})
out = pl.DataFrame(rows).join(r.group_by(study="bioproject").agg(
    runs=pl.len(), platforms=pl.col("platform").unique().sort().str.join(","), host=pl.col("grp").mode().first()), on="study")
out.sort("stratum", "study").write_csv(HERE / "picked_studies.tsv", separator="\t")
print(out.group_by("stratum").agg(pl.len(), pl.col("eligible_in_stratum").first(), other_vertebrate=(pl.col("host") == "other vertebrate").sum()))
