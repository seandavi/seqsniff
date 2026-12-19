"""E011: how far do remote fastq-dump reads (NCBI, served from AWS) scale with concurrency?

For each concurrency level, fetches the first 3,000 spots of 3 x level benchmark runs
(a fresh set per level, so nothing is warm), with the CLI's fastq-dump arguments and no
retries, then retries the failures at concurrency 8. Writes runs.tsv and summary.tsv.
Needs sra-tools on PATH. Usage (from calibration/):
uv run python experiments/e011_sra_concurrency/run.py [LEVEL ...]   (default 4 16 64 128)
"""

import concurrent.futures as cf
import random
import shutil
import subprocess
import sys
import time
from pathlib import Path

import polars as pl

HERE = Path(__file__).parent
LEVELS = [int(x) for x in sys.argv[1:]] or [4, 16, 64, 128]
SPOTS = 3000
EXE = shutil.which("fastq-dump") or sys.exit("fastq-dump is not on PATH")


def fetch(acc: str) -> tuple[int, float]:
    t = time.monotonic()
    cmd = [EXE, "-X", str(SPOTS), "-Z", "--split-spot", "--readids", "--skip-technical", acc]
    rc = subprocess.run(cmd, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL).returncode
    return rc, time.monotonic() - t


def batch(accs: list[str], level: int) -> list[tuple[str, int, float]]:
    with cf.ThreadPoolExecutor(level) as ex:
        return [(a, *r) for a, r in zip(accs, ex.map(fetch, accs), strict=True)]


runs = pl.read_csv(HERE / "../../../benchmark/labels.tsv", separator="\t")["run_accession"].to_list()
random.Random(11).shuffle(runs)
rows, off = [], 0
for level in LEVELS:
    accs = runs[off : off + 3 * level]
    off += len(accs)
    t = time.monotonic()
    res = batch(accs, level)
    wall = time.monotonic() - t
    failed = [a for a, rc, _ in res if rc != 0]
    retry = {a: rc for a, rc, _ in batch(failed, 8)} if failed else {}
    rows += [dict(run_accession=a, level=level, rc=rc, seconds=round(s, 2), wall=round(wall, 1),
                  retry_rc=retry.get(a)) for a, rc, s in res]
    print(f"level {level}: {len(accs)} runs, {len(failed)} failed in {wall:.1f} s", flush=True)

df = pl.DataFrame(rows, infer_schema_length=None)
df.drop("wall").write_csv(HERE / "runs.tsv", separator="\t")
summary = df.group_by("level").agg(
    runs=pl.len(),
    failed=(pl.col("rc") != 0).sum(),
    failed_after_retry=(pl.col("retry_rc").fill_null(0) != 0).sum(),
    wall_s=pl.col("wall").first(),
    runs_per_min=(pl.len() / pl.col("wall").first() * 60).round(0),
    median_s=pl.col("seconds").median().round(1),
    p90_s=pl.col("seconds").quantile(0.9).round(1),
).sort("level")
summary.write_csv(HERE / "summary.tsv", separator="\t")
print(summary)
