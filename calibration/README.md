# Calibration

Python workspace for building the labeled benchmark and tuning seqsniff's signals and
thresholds before the Rust implementation. See [AGENTS.md](../AGENTS.md) for the method
as prototyped and the known blind spots.

- `src/seqsniff_cal/`: the calibration package.
  - `reads.py`: read sources (ENA range requests, local FASTQ, `fastq-dump`).
  - `signals.py`: features computed from reads.
  - `cli.py`: `seqsniff-cal probe`, which writes a features TSV.
  - `evidence.py`, `benchmark.py`, `prefetch.py`: building the labeled benchmark.
- `experiments/`: the lab notebook (see its README), one directory per experiment.
- `prototype/probe_v0.py`: the 2026-12-10 probe. It fetches the first ~1.5 MB from ENA,
  then computes read-start diversity and primer hits.
- `seed/2026-12-10_probe.tsv`: 2,813 runs with their ENA labels and probe features.
  Labels are unverified unless AGENTS.md says otherwise.

## Usage

```sh
cd calibration
just check                       # ruff, pyright, pytest
just probe SRR13536361           # features for a run (or a study: PRJNA385350)
just probe --fastq reads.fastq.gz
```

Reads can also come from NCBI: `--source sra` calls `fastq-dump` (sra-tools on PATH)
for read 1 of the first 3,000 spots. If `$SEQSNIFF_CACHE` is set, read prefixes are
cached there (never committed), so signals can be recomputed offline.

The benchmark (`../benchmark/`, see its README) is built with `seqsniff-cal-evidence`,
`scripts/propose_labels.py`, and `seqsniff-cal-benchmark build|probe|check`.

Remote fetches are polite: a fixed pool of workers (`-j`, default 4), a descriptive
User-Agent, and exponential backoff. ENA refuses connections or answers 403 when
clients go too fast. See E001.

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
