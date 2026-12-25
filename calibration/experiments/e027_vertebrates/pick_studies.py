"""E027: pick non-human vertebrate studies to label (benchmark batch 4, all held out).

Uses archive metadata only; no seqsniff verdict exists for these runs when they are picked.
Strata are host group x what the archive says the run is. Within a stratum, studies come in
CRC32 order of the accession, as in E013's pick_studies.py. Eligible: at least MIN_RUNS
runs in the stratum, at least one PMC Open Access paper naming the BioProject, and not
already in the benchmark or picked before.

  pick_studies.py strata SCOPE/runs.parquet TAXDUMP_DIR OUT/strata.parquet
      then count PMC papers per BioProject (pmc_counts.py, run in cdsci-lake)
  pick_studies.py pick OUT/strata.parquet OUT/pmc_counts.tsv [topup]

`topup`: most WGS- and RNA-labeled picks turned out to be amplicon data or had no usable
Methods, leaving 7 shotgun and 4 RNA studies. It takes the next studies in those strata,
in the same order. Added after labeling the first 50 and before scoring any of them.
"""

import sys
import zlib
from pathlib import Path

import duckdb
import polars as pl

HERE = Path(__file__).parent
BENCH = HERE / "../../../benchmark"
ACC = "https://omicidx.cancerdatasci.org/data/latest/sra_accessions.parquet"
MIN_RUNS = 10
GROUPS = ["rodent", "livestock", "bird", "fish", "other"]
# label class -> studies per host group. Half of batches 1-3 could be labeled, so 50 picks
# should give 25-30 studies.
PLAN = [("WGS", 3), ("AMPLICON", 3), ("RNA", 2), ("OTHER", 1), ("host_organism", 1)]
TOPUP = [("WGS", 5), ("RNA", 2)]
TAXA = {"rodent": [9989], "livestock": [9823, 9895, 9788], "bird": [8782], "fish": [7898, 7777]}
WORDS = {  # for hosts and organism names that aren't taxonomy names ("mouse gut metagenome")
    "rodent": r"\b(mouse|mice|murine|rats?|rodents?|hamsters?|guinea pigs?)\b",
    "livestock": r"\b(pigs?|piglets?|swine|porcine|sows?|cows?|cattle|bovine|dairy|calf|calves|steers?|heifers?|sheep|ovine|lambs?|goats?|caprine|horses?|equine|rumen|yaks?|buffalo)\b",
    "bird": r"\b(chickens?|broilers?|hens?|poultry|turkeys?|ducks?|goose|geese|birds?|avian)\b",
    "fish": r"\b(fish|zebrafish|salmon|trout|carp|tilapia|sharks?)\b",
}


def strata(scope: str, tax: str, out: str) -> None:
    con = duckdb.connect()
    con.execute("load httpfs; set secret_directory='/data/davsean/tmp/nosecrets'")
    opts = "delim='|', header=false, quote='', all_varchar=true, null_padding=true, strict_mode=false"
    con.execute(f"create table nodes as select trim(column00, e'\\t ')::int id, trim(column01, e'\\t ')::int parent from read_csv('{tax}/nodes.dmp', {opts})")
    con.execute(f"create table names as select trim(column0, e'\\t ')::int id, lower(trim(column1, e'\\t ')) nm from read_csv('{tax}/names.dmp', {opts})")
    con.execute("create table grp_name(nm varchar, g varchar)")
    for g, ids in TAXA.items():
        con.execute(f"""insert into grp_name with recursive t as (
            select unnest({ids}) id union select n.id from nodes n join t on n.parent = t.id)
            select distinct nm, '{g}' from names where id in (select id from t)
            union select distinct id::varchar, '{g}' from t""")
    con.execute("""insert into grp_name with recursive t as (
        select 7742 id union select n.id from nodes n join t on n.parent = t.id)
        select distinct nm, 'other' from names where id in (select id from t)
          and nm not in (select nm from grp_name)""")  # every other vertebrate
    con.execute("create table gn as select nm, any_value(g) g from grp_name group by nm having count(distinct g) = 1")
    words = " ".join(f"when regexp_matches(txt, '{w}') then '{g}'" for g, w in WORDS.items())
    con.execute(f"""create table r as
        select s.run, s.study, s.platform, s.strat, s.src, s.organism, s.host, s.spots,
          coalesce(a.g, b.g, case {words} end, 'other') host_group,
          case when s.organism not ilike '%metagenom%' and b.g is not null then 'host_organism'
               when strat = 'AMPLICON' then 'AMPLICON'
               when strat in ('WGS', 'WGA') then 'WGS'
               when strat like '%RNA-SEQ%' or src = 'METATRANSCRIPTOMIC' then 'RNA'
               else 'OTHER' end label
        from (select *, lower(coalesce(host, '') || ' ' || coalesce(organism, '')) txt
              from '{scope}' where grp = 'other vertebrate') s
        left join gn a on a.nm = s.host left join gn b on b.nm = lower(s.organism)""")
    con.execute(f"""copy (select r.*, x.bioproject from r join
        (select accession, any_value(bioproject) bioproject from '{ACC}' where type = 'STUDY' group by 1) x
        on x.accession = r.study where x.bioproject is not null) to '{out}' (format parquet)""")
    print(con.sql(f"""select host_group, label, count(*) runs, count(distinct bioproject) studies
        from '{out}' group by all order by all""").pl())


def pick(strata_pq: str, counts: str, topup: str = "") -> None:
    r = pl.read_parquet(strata_pq)
    paper = set(pl.read_csv(counts, separator="\t").filter(pl.col("papers") >= 1)["accession"])
    used = set(pl.read_csv(BENCH / "candidates.tsv", separator="\t")["study"])
    n = r.group_by("host_group", "label", "bioproject").len().filter(pl.col("len") >= MIN_RUNS)
    rows: list[dict] = []
    for label, k in TOPUP if topup else PLAN:
        for g in GROUPS:
            c = n.filter((pl.col("host_group") == g) & (pl.col("label") == label))["bioproject"].to_list()
            ok = sorted((s for s in c if s in paper and s not in used), key=lambda s: zlib.crc32(s.encode()))
            for s in ok[:k]:
                used.add(s)
                rows.append({"study": s, "host_group": g, "label": label, "eligible_in_stratum": len(ok)})
    out = pl.DataFrame(rows).join(
        r.group_by(study="bioproject").agg(runs=pl.len(), platforms=pl.col("platform").unique().sort().str.join(",")),
        on="study")
    out.write_csv(HERE / f"picked_studies{'_topup' if topup else ''}.tsv", separator="\t")
    with pl.Config(tbl_rows=60):
        print(out)


if __name__ == "__main__":
    {"strata": strata, "pick": pick}[sys.argv[1]](*sys.argv[2:])
