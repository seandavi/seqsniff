# E034: the vertebrate surveys on CU's Alpine cluster

**Question.** How many concurrent fetches will SRA serve cleanly from Alpine, and can the surveys queued
in E028 run there instead of on onclappc02?

**Answer.** At least 640, once runs are read straight from the SRA Open Data bucket. Through NCBI's locate
service, fetches started failing at 160. The scan ran at 320, one step below the highest level tested, and all
2,310 chunks finished in about 19 hours (2026-12-24 19:40 to 2026-12-25 about 14:55 MST).

## The scan

- **Coverage:** all 4,617,278 runs have a row, and every chunk's run list matches its input.
- **Failed fetches:** 93 of 4.59 million at 14:33 on 2026-12-25, with 8 chunks to go. The automatic stop never triggered.
- **No verdict from NCBI:** 20,671 runs (0.45%). All but 11 aren't there; `vdb-dump` output for those 11 couldn't be used.
- **One chunk ran out of memory** at 16 GB (`vertebrates-v0.2.1/00098`). It finished with 48 GB, using 21.

Verdicts before the ENA retry, as a share of the runs with one:

| Verdict | `vertebrates-v0.2.1` | `vertebrates-amplicon-v0.2.1` |
|---|---|---|
| amplicon | 530,914 (46.3%) | 3,248,258 (94.2%) |
| shotgun | 502,982 (43.8%) | 48,507 (1.4%) |
| metatranscriptome | 69,624 (6.1%) | 40,566 (1.2%) |
| low-info | 31,040 (2.7%) | 86,812 (2.5%) |
| mixed | 13,224 (1.2%) | 24,680 (0.7%) |
| Disagree with the archive's label | 200,441 (17.5%) | 113,753 (3.3%) |

The disagreements haven't been checked by hand. The largest group is 85,936 runs labeled RNA-Seq and called amplicon.

## Step-up test

Each task reads one chunk of 2,000 runs at 32 fetches, on 6 cores. The tasks of a step start together;
runs a minute covers the time when all of them were busy.

| Tasks | Fetches at once | Runs | Minutes all busy | Runs/min | Failed fetches | Median s | p90 s |
|---|---|---|---|---|---|---|---|
| 5 | 160 | 10,000 | 4.2 | 1,989 | 0 | 2.7 | 3.1 |
| 10 | 320 | 20,000 | 4.1 | 4,538 | 0 | 2.6 | 3.0 |
| 20 | 640 | 40,000 | 3.8 | 9,035 | 1 (a `vdb-dump` crash; the retry worked) | 2.6 | 3.1 |

Throughput still rises in proportion at 640, so the limit wasn't found. "Failed" leaves out runs that aren't
at NCBI. The times are for each `vdb-dump` call.

**The first attempt failed at 5 tasks.** With accessions looked up through the locate service, as on
onclappc02, 2 tasks were clean (4,000 runs). At 5 tasks, one had 17 of its first 307 fetches fail with
`Failed to call external services` (exit code 64, as in E011 at 128 fetches), and the stop rule ended the step.
`shim.sh`, which stands in for `vdb-dump` and `fastq-dump`, now opens
`https://sra-pub-run-odp.s3.amazonaws.com/sra/RUN/RUN` and asks the locate service only when the bucket doesn't
have the run. That is also about a second faster per run. So E011's limit was probably the locate service too,
though this doesn't prove it.

**Smoke test.** 519 runs from the catalog scan, from 11 platforms and weighted to long reads, gave the same
result in every column as 0.3.2 on onclappc02 with sra-tools' normal settings, both before and after the change to
the bucket. The same 4 runs failed in both places (not at NCBI). The slices tables were compared before the
change only: they differed just in the timestamps inside error messages.

**Clean disks.** No new or changed file in home or in the shared `ncbi` folder after 38 finished chunks. A check
every 5 s on each node never saw an SRA cache file. `$SLURM_SCRATCH` is a local ext4 disk with over 300 GB free.

**Cost.** A chunk takes 4-6 minutes, about 4.5 cores and usually 3 GB (up to 7.6 GB, from long reads; the first
smoke test ran out of memory at 8 GB). All 2,310 chunks need about 1,150 core-hours, 18-19 hours at 10 tasks, and about
12 GB of output.

## Running it

`chunk.sbatch` does one chunk; `worker.sbatch` does ten in a row, because Alpine allows 1,000 submitted jobs per
user and the cmgd pipeline shares that. `prepare.py` makes the smoke-test chunk and a shuffled order. In
`/scratch/alpine/$USER/seqsniff-survey`:

    sbatch --account=amc-general --array=0-227%10 -o logs/main-%A_%a.out worker.sbatch $PWD/lists/main

- **Results:** `PART/chunks/ID.tsv` and `PART/slices/chunks-ID.tsv`, laid out as `corpus_run.py` expects, plus
  every fetch's timing in `PART/fetch/`.
- **Resume:** submit the list again; finished chunks are skipped.
- **Stop:** `touch STOP`. Tasks do this themselves when over 5% of a chunk's fetches fail, or after 3 answers that
  look like a block (403, 429, refused).
- **After the scan:** copy the results to onclappc02, then `finish.sh`: the ENA retry and one table per survey.

## Run list

The target is exactly E028's two parts, in their existing chunks of 2,000. In each part, the accessions in
the chunk files match `todo.parquet`, in the same order.

| Set | Runs | Chunks | Made by |
|---|---|---|---|
| `vertebrates-v0.2.1` | 1,162,584 | 582 | `e028_vertebrate_survey/prepare.sql` |
| `vertebrates-amplicon-v0.2.1` | 3,454,694 | 1,728 | `e028_vertebrate_survey/prepare_part2.sql` |
| Total to scan | 4,617,278 | 2,310 | |

No run is in both parts, and none is in the catalog scan (E026, 981,889 runs). With the catalog the
total is 5,599,167, which fits the "5-6M appropriate runs". Not included, from the same scope table:
806,991 amplicon-labeled runs with a body site or generic name and no host, and about 6M non-vertebrate runs.

## sra-tools writes cache files even with caching off

With `cache-enabled = "false"` and `cache-disabled = "true"`, `vdb-dump` 3.4.1 still creates
`<run>.sra.cache` and `.sra.lock` in `TMPDIR` (seen with `strace`; they are gone when it exits).
`/CACHINGPARAMS/CACHETEEVER = "0"` stops that: no file was created, for 12 runs with `vdb-dump` and one
SOLiD run with `fastq-dump`. The output was identical in all 13.

On its own that setting is slower. A larger `BLOCKSIZE` gets the time back. Mean seconds per run, 4 runs
x 3 repeats, 6 at a time on onclappc02:

| Setting | Seconds |
|---|---|
| Default (cache files) | 3.6 |
| No cache files | 6.2 |
| No cache files, 64 KB blocks | 5.1 |
| No cache files, 256 KB blocks | 3.8 |
| No cache files, 512 KB blocks | 3.6 |
| No cache files, 1 MB blocks | 3.6 |

Output was identical in every setting. `sra-nocache.mkfg` is the 1 MB version (replace `@LOCAL@` with the
job's local directory and point `NCBI_SETTINGS` at the file). Not measured: how much more 1 MB blocks
download.

## Binary

0.3.2 built from 3fbd1f8 for `x86_64-unknown-linux-musl`, statically linked:
sha256 `de1165a802b69d4860b6fec2a1637ef3d9faf666c95e2f5e274025e49a193b81`. The build is in
`/data/davsean/tmp/seqsniff-musl/` (7-day cleanup). The survey's
0.3.2 binary on onclappc02 is a separate, dynamically linked build of the same `src/`.

    CC_x86_64_unknown_linux_musl=gcc cargo build --release --locked --target x86_64-unknown-linux-musl

sra-tools needs `vdb-dump-orig`, `fastq-dump-orig` and `sratools` next to the `vdb-dump` and `fastq-dump`
links, plus the `ncbi/` folder.

## Alpine, from the login node (read-only checks)

- Account `amc-general`, partition `acpu`, QOS `cpu-normal`: 1,000 submitted jobs per user, 128 nodes, 1 day.
- Home is at 84% of 2 GB. `~/ncbi` links to shared scratch, so sra-tools' default paths must not be used.

## The queued surveys on onclappc02

Cancelled 2026-12-24, before they started and after 27 chunks of the main scan had finished cleanly on Alpine. The catalog scan (E026)
and its finishing step weren't touched. Don't use `bin-0.3.1/start.sh` to resume the catalog scan: it starts
these too. E026's `finish.sh` was stopped on 2026-12-26, after it had finished the catalog.
