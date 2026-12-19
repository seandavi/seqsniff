"""E013: cache the first 10,000 reads of every candidate run in $SEQSNIFF_CACHE.

10k rather than 3k: the first 3k and 5k reads are prefixes of the first 10k, so one fetch
serves the read-depth comparisons #47 asks for (3k / 5k / 10k).

Runs the corpus read from NCBI are fetched with fastq-dump (32 at a time: half of
E011's per-host limit, so other work on the host keeps headroom). Runs only ENA had
(`source == ena`) get a filereport lookup plus a range request, 4 at a time, as ENA asks.
Reads land in $SEQSNIFF_CACHE as {run}.sra1.10000.fq.gz (NCBI, the benchmark's naming)
or {run}.ena.10000.fq.gz (ENA), so later experiments find any run by accession and still
know where its reads came from. Cached runs are skipped, so this resumes. Usage (from calibration/):
  SEQSNIFF_CACHE=... uv run python experiments/e013_corpus/prefetch.py
Writes prefetch_failed.tsv here (runs that couldn't be cached).
"""

import concurrent.futures as cf
import gzip
import os
from pathlib import Path

import polars as pl

from seqsniff_cal.reads import ena_filereport, ena_head, fastq_dump

HERE = Path(__file__).parent
CACHE = Path(os.environ["SEQSNIFF_CACHE"])
READS = 10_000
ENA_BYTES = 6_000_000  # about 10k gzipped reads (1.5 MB holds about 3k)
c = pl.read_csv(HERE / "candidates.tsv", separator="\t", infer_schema_length=0)
todo = c.filter(~pl.col("run_accession").map_elements(
    lambda r: any((CACHE / f"{r}.{s}.{READS}.fq.gz").exists() for s in ("sra1", "ena")), return_dtype=pl.Boolean))


def sra(run: str) -> str:
    fastq_dump(run, READS)
    return ""


def ena(run: str) -> str:
    rows = ena_filereport(run)
    url = rows[0]["fastq_ftp"].split(";")[0] if rows else ""
    if not url:
        return "no fastq_ftp in ENA"
    reads = ena_head(url, READS, ENA_BYTES)
    if not reads:
        return "no reads in the first range of the ENA FASTQ"
    path = CACHE / f"{run}.ena.{READS}.fq.gz"
    tmp = path.with_suffix(".part")
    with gzip.open(tmp, "wt") as fh:
        fh.writelines(f"@{r.name}\n{r.seq}\n+\n{r.qual}\n" for r in reads)
    tmp.rename(path)
    (CACHE / f"{url.rsplit('/', 1)[-1]}.{ENA_BYTES}").unlink(missing_ok=True)  # raw range; reads kept above
    return ""


failed = []
for source, fn, workers in [("sra", sra, 32), ("ena", ena, 4)]:
    runs = todo.filter(pl.col("source") == source)["run_accession"].to_list()
    print(f"{len(runs):,} runs to cache from {source}", flush=True)

    def safe(r: str, fn=fn) -> str:
        try:
            return fn(r)
        except Exception as e:  # noqa: BLE001
            return f"{type(e).__name__}: {e}"[:200]

    with cf.ThreadPoolExecutor(workers) as ex:
        for i, (r, err) in enumerate(zip(runs, ex.map(safe, runs), strict=True)):
            if err:
                failed.append(dict(run_accession=r, source=source, error=err))
            if i % 1000 == 0:
                print(f"{source} {i:,}/{len(runs):,}, {len(failed):,} failed", flush=True)
pl.DataFrame(failed, schema={"run_accession": pl.String, "source": pl.String, "error": pl.String}).write_csv(
    HERE / "prefetch_failed.tsv", separator="\t")
print(f"done; {len(failed):,} failed")
