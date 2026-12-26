-- E038: every run in scope that E026 (catalog) and E028 (vertebrates) didn't scan. Out: OUT/todo.parquet.
-- Scope: public SRA runs whose source or organism says metagenome (scope_all.parquet, omicidx release of 2026-12-22).
LOAD httpfs; SET memory_limit='80GB'; SET preserve_insertion_order=false;
CREATE TABLE done AS SELECT DISTINCT run_accession run FROM (
  SELECT run_accession FROM read_parquet(getenv('CORPUS') || '/olm-2026-12-23-v0.2.1/runs.parquet')
  UNION ALL SELECT run_accession FROM read_parquet(getenv('CORPUS') || '/vertebrates-v0.2.1/todo.parquet')
  UNION ALL SELECT run_accession FROM read_parquet(getenv('CORPUS') || '/vertebrates-amplicon-v0.2.1/todo.parquet'));
CREATE TABLE pick AS SELECT run, any_value(grp) grp, any_value(labeled_amplicon) labeled_amplicon, any_value(spots) spots, any_value(bases) bases
  FROM read_parquet(getenv('CORPUS') || '/scope-2026-12-23/runs.parquet') WHERE run NOT IN (SELECT run FROM done) GROUP BY run;
CREATE TABLE exp AS SELECT accession, any_value(study_accession) study_accession, any_value(sample_accession) sample_accession,
    any_value(library_strategy) library_strategy, any_value(library_selection) library_selection, any_value(library_source) library_source,
    any_value(platform) instrument_platform, any_value(instrument_model) instrument_model, any_value(library_layout) library_layout
  FROM 'https://omicidx.cancerdatasci.org/data/latest/sra_experiments.parquet' GROUP BY 1;
CREATE TABLE r AS SELECT accession, any_value(experiment_accession) experiment FROM 'https://omicidx.cancerdatasci.org/data/latest/sra_runs.parquet'
  WHERE accession IN (SELECT run FROM pick) GROUP BY 1;
CREATE TABLE todo AS SELECT p.run run_accession, x.* EXCLUDE (accession), p.spots read_count, p.bases base_count, p.grp, p.labeled_amplicon
  FROM pick p JOIN r ON r.accession = p.run JOIN exp x ON x.accession = r.experiment;
COPY (FROM todo ORDER BY md5(run_accession || 'e038')) TO (getenv('OUT') || '/todo.parquet') (FORMAT parquet);
SELECT (SELECT count(*) FROM pick) picked, count(*) n, count(DISTINCT run_accession) d, count(DISTINCT study_accession) studies FROM todo;
SELECT grp, labeled_amplicon, count(*) n, count(DISTINCT study_accession) studies FROM todo GROUP BY ALL ORDER BY n DESC;
SELECT instrument_platform, count(*) n, sum((read_count < 1000)::int) under_1000_reads FROM todo GROUP BY 1 ORDER BY 2 DESC LIMIT 8;
