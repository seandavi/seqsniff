"""Cache read prefixes for a sample of runs from each candidate study.

Samples up to --per-group runs per (strategy, instrument, organism) group in each study,
so features exist for every subset a benchmark rule might select. Needs $SEQSNIFF_CACHE.
"""

from __future__ import annotations

import argparse
import concurrent.futures as cf
import os
import zlib
from collections import defaultdict
from pathlib import Path

import polars as pl

from .reads import ena_filereport, fastq_dump, head_bytes

BENCH = Path(__file__).resolve().parents[3] / "benchmark"
GROUP = ("library_strategy", "instrument_model", "scientific_name")


def main(argv: list[str] | None = None) -> None:
    ap = argparse.ArgumentParser(prog="seqsniff-cal-prefetch")
    ap.add_argument("studies", nargs="*")
    ap.add_argument("--candidates", type=Path, default=BENCH / "candidates.tsv")
    ap.add_argument("--per-group", type=int, default=15)
    ap.add_argument("--extra-runs", nargs="*", default=[], help="specific runs to include")
    ap.add_argument("-j", "--workers", type=int, default=3)
    ap.add_argument("--source", choices=["ena", "sra"], default="ena")
    a = ap.parse_args(argv)
    assert os.environ.get("SEQSNIFF_CACHE"), "set SEQSNIFF_CACHE"
    studies = a.studies or pl.read_csv(a.candidates, separator="\t")["study"].to_list()
    urls: list[tuple[str, str]] = []
    for s in studies + a.extra_runs:
        groups: dict[tuple, list[dict]] = defaultdict(list)
        for r in ena_filereport(s):
            if r["fastq_ftp"]:
                groups[tuple(r[k] for k in GROUP)].append(r)
        for rs in groups.values():
            rs.sort(key=lambda x: zlib.crc32(x["run_accession"].encode()))  # same order as build
            urls += [(r["run_accession"], r["fastq_ftp"].split(";")[0]) for r in rs[: a.per_group]]
    print(f"{len(urls)} runs to cache", flush=True)

    def get(ru: tuple[str, str]) -> str:
        try:
            if a.source == "ena":
                head_bytes(ru[1])
            else:
                fastq_dump(ru[0])
            return "ok"
        except Exception as e:  # noqa: BLE001
            return f"{ru[0]} {type(e).__name__}: {e}"[:150]

    with cf.ThreadPoolExecutor(a.workers) as ex:
        for i, res in enumerate(ex.map(get, urls)):
            if res != "ok" or i % 50 == 0:
                print(i, res, flush=True)


if __name__ == "__main__":
    main()
