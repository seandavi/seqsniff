-- E028: runs to probe beyond the catalog. Run in the scope directory (see README).
-- In: runs.parquet (E027's scope.sql). Out: ../vertebrates-v0.2.0/todo.parquet
LOAD httpfs; SET secret_directory='/data/davsean/tmp/nosecrets'; SET memory_limit='40GB';
CREATE TABLE pick AS
  SELECT run, grp, labeled_amplicon FROM (
    SELECT *, row_number() OVER (PARTITION BY grp, study, platform, labeled_amplicon ORDER BY md5(run)) k FROM 'runs.parquet')
  WHERE NOT in_catalog AND (
    (NOT labeled_amplicon AND grp IN ('human', 'other vertebrate', 'body site or generic, no host given'))
    OR (labeled_amplicon AND grp IN ('human', 'other vertebrate') AND k <= 5));
CREATE TABLE exp AS SELECT accession, any_value(study_accession) study_accession, any_value(sample_accession) sample_accession,
    any_value(library_strategy) library_strategy, any_value(library_selection) library_selection, any_value(library_source) library_source,
    any_value(platform) instrument_platform, any_value(instrument_model) instrument_model, any_value(library_layout) library_layout
  FROM 'https://omicidx.cancerdatasci.org/data/latest/sra_experiments.parquet' GROUP BY 1;
CREATE TABLE r AS SELECT accession, any_value(experiment_accession) experiment FROM 'https://omicidx.cancerdatasci.org/data/latest/sra_runs.parquet' GROUP BY 1;
COPY (SELECT p.run run_accession, x.* EXCLUDE (accession), s.spots read_count, s.bases base_count, p.grp, p.labeled_amplicon
  FROM pick p JOIN r ON r.accession = p.run JOIN exp x ON x.accession = r.experiment JOIN 'runs.parquet' s ON s.run = p.run
  -- Salted, because plain md5 already chose which amplicon runs are in.
  ORDER BY md5(p.run || 'order')) TO '../vertebrates-v0.2.0/todo.parquet' (FORMAT parquet);
SELECT grp, labeled_amplicon, count(*) n, count(DISTINCT study_accession) studies FROM '../vertebrates-v0.2.0/todo.parquet' GROUP BY ALL ORDER BY ALL;
SELECT count(*) n, count(DISTINCT run_accession) d, (SELECT count(*) FROM pick) picked FROM '../vertebrates-v0.2.0/todo.parquet';
SELECT library_strategy, library_layout, instrument_platform, count(*) n FROM '../vertebrates-v0.2.0/todo.parquet' GROUP BY ALL ORDER BY n DESC LIMIT 6;
