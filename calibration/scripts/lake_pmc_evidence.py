"""Export PMC Open Access text about benchmark studies from cdsci-lake to Parquet.

Runs inside the cdsci-lake environment (it needs `cdsci.lake`), e.g.
  cd ../cdsci-lake && CU_OPENALEX_LAKE_BACKEND=postgres uv run python \
     ../seqsniff/calibration/scripts/lake_pmc_evidence.py STUDIES.txt OUT_DIR

Writes OUT_DIR/mentions.parquet (every sentence that names a study accession) and
OUT_DIR/passages.parquet (Methods/Results passages of the papers that mention them).
cdsci-lake's pmc tables are the PMC OA BioC corpus; the snapshot version is kept.
"""

import sys
from pathlib import Path

from cdsci.lake.connect import lake_connect

studies = [s.strip() for s in Path(sys.argv[1]).read_text().split() if s.strip()]
out = Path(sys.argv[2])
out.mkdir(parents=True, exist_ok=True)
con = lake_connect(read_only=True)
con.execute("create temp table want(accession varchar)")
con.executemany("insert into want values (?)", [(s,) for s in studies])
con.sql("""
    create temp table m as
    select m.accession, m.pmcid, d.doi, d.title, d.license, m.section_type, m.sentence
    from lake.pmc.accession_mention m join want using (accession)
    left join lake.pmc.documents d using (pmcid)
""")
con.sql("select * from m").write_parquet(str(out / "mentions.parquet"))
# The paper ids go in as a literal list: with a subquery DuckDB scans all of
# pmc.passages (over 30 min for 114 papers on 2026-12-21); a literal list prunes files
# (about 12 min). The ids come from the export above, not from user input.
ids = ",".join(f"'{r[0]}'" for r in con.sql("select distinct pmcid from m").fetchall())
con.sql(f"""
    select p.pmcid, p.passage_index, p.section_type, p.passage_type, p.text, p.snapshot_version
    from lake.pmc.passages p
    where p.pmcid in ({ids or "''"})
      and p.section_type in ('METHODS', 'RESULTS', 'SUPPL', 'ABSTRACT', 'TITLE')
""").write_parquet(str(out / "passages.parquet"))
print(
    con.sql("select count(*), count(distinct pmcid), count(distinct accession) from m").fetchall()
)
