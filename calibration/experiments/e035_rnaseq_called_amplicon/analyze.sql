-- E035: runs labeled RNA-Seq and called amplicon, by study. See run.sh for the inputs.
SET memory_limit = '40GB';
CREATE TABLE v AS SELECT * FROM read_csv([getenv('RUN') || '/' || d || '/[0-9][0-9][0-9][0-9][0-9].tsv' FOR d IN ['chunks', 'retry']], delim='\t', all_varchar=true, quote='', union_by_name=true)
  WHERE coalesce(error, '') = '' AND library_strategy = 'RNA-Seq';
CREATE TABLE r AS SELECT *, uniq20_frac::double u20, primer_any_frac::double prim, rrna_ssu_frac::double ssu FROM v WHERE verdict = 'amplicon';
-- A retried run has two rows (its first, failed attempt too), both with its group's summary.
CREATE TABLE cc AS SELECT DISTINCT run_accession, group_majority, try_cast(group_agreement AS double) agreement, try_cast(group_runs AS int) n
  FROM read_csv('crosscheck.tsv', delim='\t', all_varchar=true, quote='');
-- What the study says about itself. NCBI writes titles like "RNA-Seq of human stool" from the label itself, so those go.
CREATE TABLE txt AS
  SELECT k.study_accession, regexp_replace(lower(coalesce(any_value(s.title), '') || ' ' || coalesce(any_value(s.abstract), '') || ' ' || coalesce(any_value(x.t), '')),
    'rna-seq of [^¦]{0,40}', ' ', 'g') t, any_value(s.title) title
  FROM (SELECT DISTINCT study_accession FROM r WHERE study_accession IS NOT NULL) k
  LEFT JOIN (FROM 'https://omicidx.cancerdatasci.org/data/latest/sra_studies.parquet') s ON s.accession = k.study_accession
  LEFT JOIN (SELECT study_accession sa, string_agg(DISTINCT left(coalesce(title, '') || ' ' || coalesce(design, '') || ' ' || coalesce(library_construction_protocol, ''), 1500), ' ¦ ') t
             FROM 'https://omicidx.cancerdatasci.org/data/latest/sra_experiments.parquet' WHERE library_strategy = 'RNA-Seq' GROUP BY 1) x ON x.sa = k.study_accession
  GROUP BY 1;
CREATE TABLE c AS SELECT study_accession, title,
  regexp_matches(t, '16s|18s|\bits[12]?\b|amplicon|metabarcod|v3[-–_ ]?v4|v4 region|\bv4\b|rrna gene|rdna|515f|341f|806r|338f') marker,
  regexp_matches(t, 'dna (was|were|extract|isolat)|genomic dna|dna kit|dna mini|microbial dna|bacterial dna|dna stool') dna,
  regexp_matches(t, 'metatranscriptom|cdna|reverse transcri|mrna|total rna|rna extract|rna (was|were)|rna[- ]?seq|transcriptom') rna FROM txt;
CREATE TABLE st AS
  SELECT v.study_accession, count(*) rnaseq_labeled, count(*) FILTER (verdict = 'amplicon') called_amplicon FROM v WHERE v.study_accession IS NOT NULL GROUP BY 1 HAVING called_amplicon > 0;
CREATE TABLE studies AS
  SELECT st.*, called_amplicon >= 0.8 * rnaseq_labeled AND rnaseq_labeled >= 5 AS study_wide,
    CASE WHEN marker THEN 'marker gene' WHEN dna THEN 'DNA, no marker gene' WHEN rna THEN 'RNA only' ELSE 'silent' END AS study_text,
    m.*  EXCLUDE (s), c.title
  FROM st JOIN c USING (study_accession) JOIN (SELECT study_accession s, mode(library_source) AS library_source, mode(library_selection) library_selection,
    mode(target) target, round(median(ssu), 3) ssu_frac, round(median(prim), 3) primer_frac, round(median(u20), 3) distinct_starts,
    count(*) FILTER (u20 >= 0.6 AND prim < 0.3) suspect_runs FROM r GROUP BY 1) m ON m.s = st.study_accession;
COPY (FROM studies ORDER BY called_amplicon DESC, study_accession) TO 'studies.tsv' (DELIMITER '\t', HEADER);
COPY (SELECT * FROM (
  SELECT 'rnaseq_labeled' AS stat, count(*) AS n FROM v
  UNION ALL SELECT 'rnaseq_studies', count(DISTINCT study_accession) FROM v
  UNION ALL SELECT 'called_' || verdict, count(*) FROM v GROUP BY verdict
  UNION ALL SELECT 'ssu_half', count(*) FROM r WHERE ssu >= 0.5
  UNION ALL SELECT 'starts_below_0.2', count(*) FROM r WHERE u20 < 0.2
  UNION ALL SELECT 'suspect_random_starts_no_primer', count(*) FROM r WHERE u20 >= 0.6 AND prim < 0.3
  UNION ALL SELECT 'crosscheck_confident_amplicon', count(*) FROM r JOIN cc USING (run_accession) WHERE group_majority = 'amplicon' AND agreement >= 0.8 AND cc.n >= 5
) ORDER BY 1) TO 'summary.tsv' (DELIMITER '\t', HEADER);
FROM 'summary.tsv';
SELECT study_wide, study_text, count(*) studies, sum(called_amplicon) runs FROM studies GROUP BY ALL ORDER BY 1 DESC, 4 DESC;
