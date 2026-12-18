# Calibration

Python workspace for building the labeled benchmark and tuning seqsniff's signals and
thresholds before the Rust implementation. See [AGENTS.md](../AGENTS.md) for the method
as prototyped and the known blind spots.

- `prototype/probe_v0.py`: the 2026-12-10 probe. It fetches the first ~1.5 MB from ENA,
  then computes read-start diversity and primer hits.
- `seed/2026-12-10_probe.tsv`: 2,813 runs with their ENA labels and probe features.
  Labels are unverified unless AGENTS.md says otherwise.

Columns in `seed/*.tsv`:

| Column | Meaning |
|---|---|
| `run_accession`, `study_accession` | ENA/SRA accessions |
| `library_strategy` … `base_count` | ENA `filereport` fields, as submitted |
| `reads_sampled` | reads parsed from the first ~1.5 MB (at most 3,000) |
| `read_len_median` | median read length |
| `top10_prefix_frac` | share of reads whose first 20 bases are among the 10 most common |
| `uniq20_frac` | distinct first-20-base prefixes ÷ reads |
| `primer_hits` | JSON: primer name → fraction of reads with a match in the first 40 bases |
| `its_prefix_frac` | ITS motif fraction (only for PRJNA208535 NovaSeq runs) |
| `probe_error` | fetch error, if the run couldn't be read |
