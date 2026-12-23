"""E027: PMC Open Access papers per BioProject. Runs in the cdsci-lake environment, like
scripts/lake_pmc_evidence.py:  pmc_counts.py STRATA.parquet OUT.tsv"""

import sys

from cdsci.lake.connect import lake_connect

con = lake_connect(read_only=True)
con.execute(f"create temp table want as select distinct bioproject accession from '{sys.argv[1]}'")
con.execute(f"""copy (select accession, count(*) mentions, count(distinct pmcid) papers
    from lake.pmc.accession_mention join want using (accession) group by 1 order by 1)
    to '{sys.argv[2]}' (delimiter '\t', header)""")
