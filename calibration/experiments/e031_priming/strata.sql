LOAD httpfs; SET secret_directory='/data/davsean/tmp/nosecrets'; SET temp_directory='/data/davsean/tmp/t5'; SET memory_limit='40GB';
.mode markdown
-- E031: strata for batch 5 from archive metadata and the submitter's library protocol text.
-- In: runs.parquet from E027's scope.sql. Human and other vertebrate runs not labeled amplicon.
CREATE TABLE x AS SELECT r.accession run, any_value(lower(coalesce(e.library_construction_protocol,'')||' '||coalesce(e.design,'')||' '||coalesce(e.title,''))) prot FROM 'https://omicidx.cancerdatasci.org/data/latest/sra_runs.parquet' r JOIN 'https://omicidx.cancerdatasci.org/data/latest/sra_experiments.parquet' e ON e.accession=r.experiment_accession WHERE r.accession IN (SELECT run FROM '/data/davsean/seqsniff-corpus/scope-2026-12-23/runs.parquet' WHERE grp IN ('human','other vertebrate') AND NOT labeled_amplicon) GROUP BY 1;
COPY (SELECT s.run, s.study, s.platform, s.strat, s.src, s.organism, s.grp, x.prot, CASE
  WHEN strat='WGA' OR regexp_matches(prot,'sispa|random.{0,12}(prim|hexamer|amplif)|repli-?g|genomiphi|multiple displacement|\bmda\b|whole genome amplif|phi ?29|transplex|picoplex') THEN CASE WHEN strat LIKE '%RNA-SEQ%' OR src LIKE '%TRANSCRIPTOMIC%' THEN 'rna' ELSE 'amplified_dna' END
  WHEN strat LIKE '%RNA-SEQ%' OR src='METATRANSCRIPTOMIC' THEN 'rna'
  WHEN strat='WGS' AND platform IN ('OXFORD_NANOPORE','PACBIO_SMRT') THEN 'long_read'
  WHEN strat='WGS' AND regexp_matches(prot,'qiaseq fx|hyper ?plus|fragmentase|ultra ii fs|enzymatic|ez library|xgen dna.{0,8}ez') THEN 'enzymatic'
  WHEN strat='WGS' THEN 'background' END stratum
 FROM '/data/davsean/seqsniff-corpus/scope-2026-12-23/runs.parquet' s JOIN x USING(run)) TO '/data/davsean/seqsniff-corpus/scope-2026-12-23/batch5_runs.parquet' (FORMAT parquet);
SELECT stratum, count(*) runs, count(distinct study) studies FROM '/data/davsean/seqsniff-corpus/scope-2026-12-23/batch5_runs.parquet' GROUP BY 1 ORDER BY 1;
