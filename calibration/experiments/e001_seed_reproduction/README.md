# E001: Reproducing the prototype probe

**Question.** Does `seqsniff_cal` (reader + v0 signals) compute the same features as
`prototype/probe_v0.py` did for the 2026-12-10 seed?

**Method.** We took a stratified sample of 66 seed runs: up to 6 per study and per
archive `library_strategy`, with seed 1. We re-fetched the first 1.5 MB of each run's
first FASTQ from ENA (2026-12-18, 3 concurrent requests) and compared the v0 features
with the seed: median read length, `top10_prefix_frac`, `uniq20_frac`, and the 515F and
341F primer fractions.

**Result.** All 55 runs that returned FASTQ match the seed exactly on every feature
(`summary.tsv`). The packaged reader differs from the prototype in two ways that would
matter if they ever triggered: it decodes multi-member gzip, and it keeps only complete
records. Neither changed any feature on these runs.

The remaining 11 runs didn't produce features:

- 1 run (SRR27920358) is listed in ENA's filereport, but its `fastq_ftp` URL returns an
  HTML directory index instead of a file. The reader now checks for the gzip magic
  bytes and reports `not gzip` instead of zero reads.
- 10 runs failed after 6 tries with exponential backoff: connection refused, the
  connection reset before a response, or the body cut short over and over. The first
  pass, run before 403 was treated as a throttle response, also got 11 × HTTP 403.

Fetch latency for successful runs had a median of 8.5 s, an interquartile range of
3.6–19.4 s, and a maximum of 122 s. The analysis takes milliseconds.

**Decisions.**

- The reader treats 403, refused, reset, and cut-short bodies as transient. A cut-short
  range is resumed from the last byte received (`range_get`), not restarted.
- Remote mode stays network-bound, and ENA's tolerance varies from day to day. The Rust
  tool needs per-host concurrency limits, backoff, and resumable output, and the
  benchmark needs cached features so it never depends on a live re-fetch (#13).
