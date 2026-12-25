# E034: the vertebrate surveys on CU's Alpine cluster

**Question.** How many concurrent fetches will SRA serve cleanly from Alpine, and can the surveys queued
in E028 run there instead of on onclappc02?

**Status: on hold (Sean, 2026-12-24).** Nothing has been submitted to Alpine: no smoke test, no step-up test,
no scan. There is no concurrency result yet. The job scripts aren't written. An earlier go-ahead was
withdrawn, so submitting anything, or cancelling the queued surveys, needs a new one.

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
download, SOLiD runs with the larger blocks, and any of this on Alpine.

## Binary

0.3.2 built from 3fbd1f8 for `x86_64-unknown-linux-musl`, statically linked:
sha256 `de1165a802b69d4860b6fec2a1637ef3d9faf666c95e2f5e274025e49a193b81`. The build is in
`/data/davsean/tmp/seqsniff-musl/` (7-day cleanup). It has only been asked for its version. The survey's
0.3.2 binary on onclappc02 is a separate, dynamically linked build of the same `src/`.

    CC_x86_64_unknown_linux_musl=gcc cargo build --release --locked --target x86_64-unknown-linux-musl

sra-tools needs `vdb-dump-orig`, `fastq-dump-orig` and `sratools` next to the `vdb-dump` and `fastq-dump`
links, plus the `ncbi/` folder.

## Alpine, from the login node (read-only checks)

- Account `amc-general`, partition `acpu`, QOS `cpu-normal`: 1,000 submitted jobs per user, 128 nodes, 1 day.
- Home is at 84% of 2 GB. `~/ncbi` links to shared scratch, so sra-tools' default paths must not be used.
- The nodes report `TMP_DISK` 0, so Slurm can't vouch for local disk size.

**Still to check:** whether `$SLURM_SCRATCH` is set, local and big enough; whether both programs run on a
node; whether array tasks count toward the 1,000.

## The queued surveys on onclappc02

Not cancelled. From reading the scripts, they can be cancelled separately: each is its own
`e028_vertebrate_survey/pipeline.sh` process, waiting for the run before it. The catalog scan is a
different process (`e026_corpus_v2/pipeline.sh`). `finish.sh` does the catalog first, then would wait
forever for the vertebrate surveys, so it would need stopping after it logs the catalog as finished on 0.3.2.
