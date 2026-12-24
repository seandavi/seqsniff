-- E033 frame: one random WGS-labeled, DNA-source run per catalog study. duckdb < frame.sql (from this folder)
copy (
  select run_accession, study_accession, sample_accession, library_strategy, library_selection, library_source,
         instrument_platform, instrument_model, library_layout, read_count::bigint read_count, base_count::bigint base_count
  from '/data/davsean/seqsniff-corpus/olm/catalog_runs.parquet'
  where library_strategy = 'WGS' and library_source in ('METAGENOMIC', 'GENOMIC') and read_count >= 1000
    and study_accession in (select study_accession from '/data/davsean/seqsniff-corpus/olm/catalog_studies.parquet'
                            where release_retired is null and coalesce(access, 'open') <> 'controlled')
    and study_accession not in (select study from read_csv('../../../benchmark/candidates.tsv', delim='\t', header=true, all_varchar=true, quote=''))
  qualify row_number() over (partition by study_accession order by md5('e033' || run_accession)) = 1
  order by md5('e033' || study_accession)
) to '/data/davsean/seqsniff-corpus/e033/frame.meta.tsv' (delimiter '\t', header);
