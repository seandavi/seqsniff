# seqsniff: notes for agents

Read this first. The plan lives in GitHub milestones and issues; this file covers context
and conventions that aren't in them.

## What and why

A tool that reads a few thousand reads per sequencing run and says what the library
really is (shotgun, amplicon and its target, mixed, low-information), and whether the
archive's labels agree. It came out of curating public human metagenomes for
curatedMetagenomicData (`seandavi/nextflow_telemetry`, add-study issues #504–#515 and
#381), where `library_strategy` turned out to be wrong in both directions.

## Decisions (2026-12-18)

- **Two phases.** Calibrate in Python (`calibration/`) until the signals and thresholds
  are settled against a labeled benchmark. Then build the tool in Rust as one static
  binary. Thresholds live in a config file, not in code.
- **Distribution matters:** prebuilt binaries for HPC login nodes, then Bioconda. Docs
  lead with `cargo install --git`; never gate use on a tagged release.
- **Data stays on GitHub** until a large public table exists (e.g. verdicts for every run
  in the Olm Microbiome Repo, ~718k runs). That one goes to Hugging Face.
- **Remote mode is network-bound.** ENA answers 1–13 s per range request and refuses
  connections when you go too fast, so be polite: bounded concurrency, backoff, a real
  User-Agent. The analysis takes ~40 ms per run in Python. Local-file mode is CPU-bound.
  NCBI (`fastq-dump -X`, served from AWS) is much faster for bulk work: about 64
  concurrent fetches per host before timeouts start (E011). Keep the sra-tools cache
  off `/home` (`vdb-config`).
- **Out of scope:** taxonomic profiling (MetaPhlAn, SingleM) and general read QC (fastp).

## State (2026-12-18)

M0 and M1 are done: `calibration/` holds the benchmark tooling and experiments
E001–E009, and the Rust tool (`src/`) and Python bindings (`python/`) reproduce the
calibration exactly. `docs/manuscript-notes.md` collects the results.
- **Reads for calibration.** Use NCBI (`--source sra`, `fastq-dump`) with
  `$SEQSNIFF_CACHE` set; the benchmark cache is about 1.5 GB.
- **ENA.** ENA throttles unpredictably (403, refused connections).
- **Mid-file slices.** `fastq-dump -N/-X` reads slices from the middle of a run cheaply
  (E006).
- **Corpus run (E013, #22, #45).** All 981,889 Microbiome Repo catalog runs, from NCBI
  at 64 concurrent fetches, started 2026-12-19. `calibration/experiments/e013_corpus/`
  records how and why; outputs live outside git on onclappc02
  (`/data/davsean/seqsniff-corpus/`). Its `candidates.tsv` is the pool for new labels
  and for #18.
- **Label evidence.** It comes from cdsci-lake's PMC OA tables
  (`calibration/scripts/lake_pmc_evidence.py`) plus Europe PMC. The labels still need
  a human spot-check.

## Method as prototyped (`calibration/prototype/probe_v0.py`)

- Fetch the first ~1.5 MB of the run's first `fastq_ftp` file from ENA with a `Range`
  header, gunzip the partial stream, and keep up to 3,000 reads.
- **Read-start diversity:** the fraction of distinct 20-mers at read starts
  (`uniq20_frac`), and the share of reads taken by the 10 most common starts
  (`top10_prefix_frac`). Amplicon reads come out < 0.6 and high, respectively; shotgun
  reads ≥ 0.8 and low.
- **Primer hits** in the first 40 bases: 515F, 806R, 341F, 785R, 27F, 338R, 926R. ITS
  (ITS5/ITS1F/5.8S/ITS4 motifs) was checked separately.
- **Known blind spots:**
  - Fragmented amplicons (e.g. Nextera libraries built on PCR products): read starts
    look random and no primer sits at the front. The fix is a whole-read 16S fraction.
  - 454 reads carry key or barcode sequence before the primer.
  - Low-biomass runs dominated by adapter dimers look like amplicons on prefix diversity
    (`CTGTCTCTTATACACATCT…`, `AGATCGGAAGAGC…`).
  - The ITS motif `GGAAGTAAAAGTCGTAACAAGG` shows up in shotgun vaginal runs.

## Seed data (`calibration/seed/2026-12-10_probe.tsv`)

2,813 runs probed on 2026-12-10, one row per run: the ENA labels, then the probe
features. The studies are PRJNA911205 (LeeG_2026), PRJEB37249 and PRJEB38742
(MetaCardis, Ion Torrent), PRJNA208535 (vaginal, 300 of 6,593 amplicon runs sampled),
PRJNA1118035, PRJNA870099, PRJNA1074773 and PRJNA385350.

The labels have **not** all been verified. Ground truth from Methods sections exists for:

- **PRJNA911205:** WGS NovaSeq. The 16S runs are V4 MiSeq; their `sample_alias` ends in
  `_16S`.
- **PRJNA385350:** 16S V1–V3 MiSeq 2×300; shotgun is Nextera XT HiSeq 2500 on 49 samples.
- **PRJNA1118035:** Nextera XT shotgun. Its "PCR" label means library amplification.
- **PRJNA870099:** Nextera XT shotgun; synDNA and mock runs are labeled
  `synthetic metagenome`.
- **PRJNA208535:** six NovaSeq runs carry 10–57% ITS reads (SRR32535881, SRR32535839,
  SRR32535887, SRR32535886, SRR32535890, SRR32535838).
- **PRJNA1074773:** blanks SRR28197418, SRR28199597 and SRR27940695 are adapter dimers.

Other candidates to label: `PRJEB23147` (titled "Human_colon_16S", labeled WGS, reads
look shotgun with 75 bp reads); American Gut `PRJEB11419` (mixed, 33k amplicon of 47k
runs). The Olm Microbiome Repo (microbiomerepo.com) lists ~2.9k human gut studies.

## Conventions

- Python: uv, ruff (loose), pyright; polars for dataframes, not pandas; `just` as the
  task runner, not make.
- Rust: stable toolchain, `cargo fmt`, `clippy -D warnings`. Prefer few, mature crates
  (needletail, flate2, rayon, reqwest+rustls, clap, serde).
- American English. Commits are focused and imperative. PRs follow issue → branch → PR;
  merge on green.
- Never commit downloaded reads. Benchmark tables (accessions, labels, features) are fine.
- On onclappc02, scratch goes in `/data/davsean/tmp` (7-day cleanup), not `/tmp`.
