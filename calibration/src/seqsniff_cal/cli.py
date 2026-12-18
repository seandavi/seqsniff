"""seqsniff-cal: probe runs and write a features TSV.

seqsniff-cal probe SRR13536361 PRJNA385350 -o features.tsv
seqsniff-cal probe --fastq a.fastq.gz b.fastq.gz
seqsniff-cal probe --sra SRR123 (needs fastq-dump)
"""

from __future__ import annotations

import argparse
import concurrent.futures as cf
import sys
import time

import polars as pl

from . import reads as R
from .signals import v0_features


def _probe_remote(meta: dict[str, str], n: int, nbytes: int) -> dict:
    row: dict = dict(meta)
    url = (meta.get("fastq_ftp") or "").split(";")[0]
    if not url:
        return row | {"probe_error": "no fastq_ftp"}
    t = time.monotonic()
    try:
        rs = R.ena_head(url, n, nbytes)
    except Exception as e:  # noqa: BLE001 - report and continue with other runs
        return row | {"probe_error": f"{type(e).__name__}: {e}"[:120]}
    return row | v0_features(rs) | {"fetch_s": round(time.monotonic() - t, 2)}


def probe(args: argparse.Namespace) -> pl.DataFrame:
    rows: list[dict] = []
    for p in args.fastq:
        rows.append({"run_accession": p} | v0_features(R.local_fastq(p, args.reads)))
    for acc in args.sra:
        rows.append({"run_accession": acc} | v0_features(R.fastq_dump(acc, args.reads)))
    metas = [m for acc in args.accessions for m in R.ena_filereport(acc)]
    # ponytail: fixed thread pool is the politeness bound; ENA refuses connections above ~8-12.
    with cf.ThreadPoolExecutor(args.workers) as ex:
        rows += list(ex.map(lambda m: _probe_remote(m, args.reads, args.bytes), metas))
    return pl.DataFrame(rows, infer_schema_length=None)


def main(argv: list[str] | None = None) -> None:
    ap = argparse.ArgumentParser(prog="seqsniff-cal")
    sub = ap.add_subparsers(dest="cmd", required=True)
    p = sub.add_parser("probe", help="compute features for runs")
    p.add_argument("accessions", nargs="*", help="ENA/SRA run, sample or study accessions")
    p.add_argument("--fastq", nargs="*", default=[], help="local FASTQ(.gz) files")
    p.add_argument("--sra", nargs="*", default=[], help="accessions or .sra paths via fastq-dump")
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
