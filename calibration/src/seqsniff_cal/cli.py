"""seqsniff-cal: probe runs and write a features TSV.

seqsniff-cal probe SRR13536361 PRJNA385350 -o features.tsv
seqsniff-cal probe --source sra SRR13536361      (NCBI via fastq-dump instead of ENA)
seqsniff-cal probe --fastq a.fastq.gz b.fastq.gz
"""

from __future__ import annotations

import argparse
import concurrent.futures as cf
import functools
import sys
import time
from collections.abc import Callable

import polars as pl

from . import reads as R
from .signals import v0_features, v1_features

FEATURES: dict[str, Callable[[list[R.Read]], dict]] = {"v0": v0_features, "v1": v1_features}


def probe_run(meta: dict[str, str], source: str, fset: str, n: int, nbytes: int) -> dict:
    """Features for one run described by ENA metadata; errors are reported, not raised."""
    row: dict = dict(meta)
    t = time.monotonic()
    try:
        if source == "sra":
            rs = R.fastq_dump(meta["run_accession"], n)
        else:
            url = (meta.get("fastq_ftp") or "").split(";")[0]
            if not url:
                return row | {"probe_error": "no fastq_ftp"}
            rs = R.ena_head(url, n, nbytes)
    except Exception as e:  # noqa: BLE001 - report and continue with other runs
        return row | {"probe_error": f"{type(e).__name__}: {e}"[:160]}
    return row | FEATURES[fset](rs) | {"fetch_s": round(time.monotonic() - t, 2)}


def probe_many(
    metas: list[dict[str, str]],
    source: str = "ena",
    fset: str = "v1",
    n: int = R.DEFAULT_READS,
    nbytes: int = R.DEFAULT_BYTES,
    workers: int = 4,
) -> list[dict]:
    # ponytail: a fixed worker pool is the politeness bound; ENA refuses connections above
    # ~8-12. Processes, not threads: feature computation is CPU-bound Python.
    job = functools.partial(probe_run, source=source, fset=fset, n=n, nbytes=nbytes)
    with cf.ProcessPoolExecutor(workers) as ex:
        return list(ex.map(job, metas, chunksize=2))


def probe(args: argparse.Namespace) -> pl.DataFrame:
    f = FEATURES[args.features]
    rows: list[dict] = [{"run_accession": p} | f(R.local_fastq(p, args.reads)) for p in args.fastq]
    metas = [m for acc in args.accessions for m in R.ena_filereport(acc)]
    rows += probe_many(metas, args.source, args.features, args.reads, args.bytes, args.workers)
    return pl.DataFrame(rows, infer_schema_length=None)


def main(argv: list[str] | None = None) -> None:
    ap = argparse.ArgumentParser(prog="seqsniff-cal")
    sub = ap.add_subparsers(dest="cmd", required=True)
    p = sub.add_parser("probe", help="compute features for runs")
    p.add_argument("accessions", nargs="*", help="ENA/SRA run, sample or study accessions")
    p.add_argument("--fastq", nargs="*", default=[], help="local FASTQ(.gz) files")
    p.add_argument(
        "--source",
        choices=["ena", "sra"],
        default="ena",
        help="ena: HTTP range read of fastq_ftp; sra: fastq-dump from NCBI",
    )
    p.add_argument("--features", choices=list(FEATURES), default="v1")
    p.add_argument("-n", "--reads", type=int, default=R.DEFAULT_READS)
    p.add_argument("--bytes", type=int, default=R.DEFAULT_BYTES)
    p.add_argument("-j", "--workers", type=int, default=4)
    p.add_argument("-o", "--out", help="output TSV (default: stdout)")
    a = ap.parse_args(argv)
    df = probe(a)
    if a.out:
        df.write_csv(a.out, separator="\t")
    else:
        sys.stdout.write(df.write_csv(separator="\t"))


if __name__ == "__main__":
    main()
