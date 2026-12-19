# E011: How far remote `fastq-dump` reads scale with concurrency

**Question.** `--source sra` reads the first spots of a run with `fastq-dump -X`, with
no full download: sra-tools resolves the accession through NCBI's locate service
(`locate.ncbi.nlm.nih.gov`) to the SRA Open Data bucket on AWS
(`sra-pub-run-odp.s3.amazonaws.com`) and reads only the blobs it needs. How many runs
can one host fetch at once before something pushes back?

**Method.** `run.py` fetches the first 3,000 spots of benchmark runs with the CLI's
`fastq-dump` arguments at 4, 16, 64 and 128 concurrent fetches. Each level uses
3 × level fresh runs (shuffled, seed 11), with no retries. The failures are then
retried at 8 concurrent fetches. Host: onclappc02 (64 cores, campus network),
sra-tools 3.4.1 with local caching off, 2026-12-19. Per-run times are in `runs.tsv`,
and the totals are in `summary.tsv`.

**Result.**

| Concurrent fetches | Runs | Failed | Failed after retry | Runs/min | Median s | p90 s |
|---|---|---|---|---|---|---|
| 4 | 12 | 0 | 0 | 54 | 4.1 | 4.6 |
| 16 | 48 | 0 | 0 | 165 | 4.3 | 5.0 |
| 64 | 192 | 0 | 0 | 716 | 4.3 | 5.5 |
| 128 | 376 | 20 | 0 | 293 | 4.5 | 19.5 |

- **Up to 64, throughput scales with concurrency.** Time per run stays at about
  4.3 s, so nothing pushes back.
- **128 is past the limit.** About 5% of fetches fail with exit code 64 after about
  60 s, and throughput falls below the 64 level. Every failed run fetched cleanly on
  retry, so the problem is capacity, not the runs. An earlier ad hoc test the same day
  matched (64: 493 runs/min with no failures; 128: 29 of 376 timed out).
- **Where the limit is: unknown.** It could be the locate service, S3, or this host
  (128 `fastq-dump` processes on 64 cores).

**Decisions.**

- For bulk work (corpus verdicts, #22), use NCBI at about 64 concurrent fetches per
  host, with retries. That's roughly 500–700 runs a minute, against about 25 a minute
  from ENA at the CLI default of 4 (E007). At that rate, the Olm Microbiome Repo's
  ~718k runs take about a day on one host.
- Not tried: building the S3 URL directly to skip the locate call, or spreading the
  work over several hosts.
- On shared hosts, keep the sra-tools cache off `/home` (`vdb-config -s
  /repository/user/main/public/root=...` and `cache-enabled=false`).
