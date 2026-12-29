-- One run per study and library type. Host genome from the archive's organism and host text.
CREATE TABLE l AS FROM read_csv(getenv('FEATURES'), delim='\t', all_varchar=true, quote='');
CREATE TABLE p AS SELECT *, lower(coalesce(ena_scientific_name, '') || ' ' || coalesce(s.host, '')) h FROM (
  SELECT *, row_number() OVER (PARTITION BY study_accession, assay ORDER BY md5('e037' || run_accession)) k FROM l
  WHERE ena_read_count::bigint >= 1000 AND assay <> 'low-info') l LEFT JOIN (SELECT run, host FROM read_parquet(getenv('SCOPE'))) s ON s.run = l.run_accession WHERE k = 1;
COPY (SELECT run_accession, ena_read_count::bigint AS spots, ena_instrument_platform AS platform, CASE
  WHEN regexp_matches(h, 'homo|human|9606|primate|macaca|monkey|tamarin|trachypithecus') THEN 'human'
  WHEN regexp_matches(h, '\brat\b|rattus') THEN 'rat'
  WHEN regexp_matches(h, 'mouse|\bmus\b|mice|balb|c57b|crocidura|rabbit|oryctolagus') THEN 'mouse'
  WHEN regexp_matches(h, '\bbos\b|bovin|\bcow\b|holstein|goat|dama|moschus|ovis|sheep') THEN 'cow'
  WHEN regexp_matches(h, '\bsus\b|\bpig\b') THEN 'pig'
  WHEN regexp_matches(h, 'chicken|gallus|cygnus|avian|bird') THEN 'chicken'
  WHEN regexp_matches(h, 'fish|danio|salm|sparus|chanodichthys|hippocampus|schizopyge|pogonophryne') THEN 'zebrafish'
  ELSE 'human' END AS host FROM p ORDER BY md5('order' || run_accession)) TO 'runs.tsv' (DELIMITER '\t', HEADER);
COPY (SELECT run_accession, study_accession, assay FROM p ORDER BY 1) TO 'truth.tsv' (DELIMITER '\t', HEADER);
SELECT host, count(*) FROM 'runs.tsv' GROUP BY 1 ORDER BY 2 DESC; SELECT assay, count(*) FROM 'truth.tsv' GROUP BY 1;
