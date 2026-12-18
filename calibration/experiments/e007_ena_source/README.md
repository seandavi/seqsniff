# E007: The Rust CLI on every benchmark run, reading from ENA

**Question.** The calibration features (E005) came from NCBI via `fastq-dump`. Does the
Rust CLI reach the same verdicts reading ENA's FASTQ files, as users will by default?
Do its layout checks (issue #21) flag the benchmark's layout mislabels and nothing else?

**Method.** We ran `seqsniff` with default settings (`-j 4`, the first 1.5 MB of each
ENA FASTQ, 3,000 reads) on all 628 benchmark runs (`remote.tsv`, 2026-12-18; the full
run took about 30 minutes). Its verdicts were compared with the fixture's
(`calibration/experiments/e005_decision/verdicts.tsv`), and its `layout_flag` values
were tabulated (`layout_flags.tsv`).

**Result.**

- **Fetching.** All 628 runs were read from ENA, with no fetch errors. That's a change
  from the first day of this project (E001), when ENA refused many connections.
- **Verdicts.** ENA and NCBI agree on all 628 runs, and 621 of 628 are correct against
  the truth: the same 7 errors as E005.
- **Layout.** `layout_flag` fired on exactly 12 runs, all BGISEQ-500 runs in
  PRJNA758208 labeled `PAIRED`. Each has one FASTQ file whose reads are named
  `n/2` (mate 2 only) and about 100 bases per spot, the length of one read: only one
  mate was deposited. No correctly labeled run was flagged. Some runs ENA submitted
  directly (ERR) report read counts that make bases per spot look single-end, which is
  why the check needs a single FASTQ file and non-interleaved names before it flags a
  run.

**Decisions.**

- ENA range reads are the default source; `--source sra` gives the same verdicts.
- The layout check ships as `layout_flag`, separate from `label_flag`, because it
  checks layout and platform rather than the assay.
