"""Read sources: ENA HTTP range requests, local FASTQ(.gz), and fastq-dump.

Every source returns a list of `Read`s, at most `n` of them, complete records only.
"""

from __future__ import annotations

import gzip
import http.client
import json
import os
import random
import shutil
import subprocess
import time
import urllib.error
import urllib.parse
import urllib.request
import zlib
from collections.abc import Iterable
from pathlib import Path
from typing import NamedTuple

USER_AGENT = "seqsniff-calibration/0.1 (+https://github.com/seandavi/seqsniff)"
DEFAULT_BYTES = 1_500_000
DEFAULT_READS = 3000
ENA_FIELDS = [
    "run_accession",
    "study_accession",
    "sample_accession",
    "library_strategy",
    "library_selection",
    "library_source",
    "instrument_platform",
    "instrument_model",
    "library_layout",
    "scientific_name",
    "sample_alias",
    "read_count",
    "base_count",
    "fastq_ftp",
]


class Read(NamedTuple):
    name: str
    seq: str
    qual: str


def parse_fastq(lines: Iterable[str], n: int = DEFAULT_READS) -> list[Read]:
    """Parse up to `n` complete 4-line records; a truncated trailing record is dropped."""
    out: list[Read] = []
    it = iter(lines)
    for head in it:
        if len(out) >= n:
            break
        rec = [head, next(it, None), next(it, None), next(it, None)]
        if any(x is None for x in rec):
            break
        h, s, _, q = (x.rstrip("\r\n") for x in rec)  # type: ignore[union-attr]
        if not h.startswith("@") or len(s) != len(q):
            break  # truncated or malformed: stop rather than guess
        out.append(Read(h[1:], s, q))
    return out


def gunzip_partial(raw: bytes) -> str:
    """Decompress as much of a (possibly truncated, possibly multi-member) gzip as we can."""
    out: list[bytes] = []
    while raw:
        d = zlib.decompressobj(31)
        try:
            out.append(d.decompress(raw))
        except zlib.error:
            break
        raw = d.unused_data
    return b"".join(out).decode(errors="ignore")


def _complete_lines(text: str) -> list[str]:
    lines = text.split("\n")
    return lines[:-1]  # last element is partial (or empty after a final newline)


def http_get(
    url: str,
    headers: dict[str, str] | None = None,
    tries: int = 6,
    timeout: float = 120,
) -> bytes:
    """GET with a real User-Agent and exponential backoff.

    Retries refused/reset connections, timeouts, 403 (ENA's throttle answer), 429 and 5xx.
    A body cut short (`http.client.IncompleteRead`) is raised immediately so the caller
    can keep the partial bytes (see `range_get`).
    """
    hdrs = {"User-Agent": USER_AGENT, **(headers or {})}
    for attempt in range(tries):
        last = attempt == tries - 1
        try:
            req = urllib.request.Request(url, headers=hdrs)
            with urllib.request.urlopen(req, timeout=timeout) as r:
                return r.read()
        except urllib.error.HTTPError as e:
            if e.code not in (403, 429, 500, 502, 503, 504) or last:
                raise
        except http.client.IncompleteRead:
            raise
        except (urllib.error.URLError, http.client.HTTPException, TimeoutError, ConnectionError):
            if last:
                raise
        time.sleep(min(60, 2**attempt) * (0.5 + random.random()))
    raise AssertionError("unreachable")


def range_get(url: str, nbytes: int, tries: int = 6) -> bytes:
    """First `nbytes` of `url`, resuming with a new Range request when a body is cut short."""
    buf = bytearray()
    for _ in range(tries):
        try:
            buf += http_get(url, {"Range": f"bytes={len(buf)}-{nbytes - 1}"})
            return bytes(buf)
        except http.client.IncompleteRead as e:
            buf += e.partial
    raise ConnectionError(f"{url}: body cut short {tries} times ({len(buf)} bytes kept)")


def head_bytes(fastq_ftp: str, nbytes: int = DEFAULT_BYTES) -> bytes:
    """First `nbytes` of an ENA fastq file. If $SEQSNIFF_CACHE is set, prefixes are cached
    there (never committed), so signal development can rerun offline."""
    url = fastq_ftp if "://" in fastq_ftp else "https://" + fastq_ftp
    cache = os.environ.get("SEQSNIFF_CACHE")
    path = Path(cache) / f"{url.rsplit('/', 1)[-1]}.{nbytes}" if cache else None
    if path and path.exists():
        return path.read_bytes()
    raw = range_get(url, nbytes)
    if path and raw.startswith(b"\x1f\x8b"):
        path.parent.mkdir(parents=True, exist_ok=True)
        tmp = path.with_suffix(".part")
        tmp.write_bytes(raw)
        tmp.rename(path)
    return raw


def ena_head(fastq_ftp: str, n: int = DEFAULT_READS, nbytes: int = DEFAULT_BYTES) -> list[Read]:
    """First reads of an ENA fastq file, via an HTTP range request for the first `nbytes`."""
    raw = head_bytes(fastq_ftp, nbytes)
    if not raw.startswith(b"\x1f\x8b"):  # ENA sometimes serves an HTML index instead
        raise ValueError(f"not gzip: {raw[:40]!r}")
    return parse_fastq(_complete_lines(gunzip_partial(raw)), n)


def local_fastq(path: str | Path, n: int = DEFAULT_READS) -> list[Read]:
    p = Path(path)
    opener = gzip.open if p.suffix == ".gz" else open
    with opener(p, "rt", errors="ignore") as fh:  # type: ignore[operator]
        return parse_fastq(fh, n)


def is_permanent(stderr: str) -> bool:
    """A fastq-dump error that retrying won't fix: the run isn't at NCBI or is access-controlled."""
    return "item not found" in stderr or "Access denied" in stderr


def fastq_dump(accession_or_path: str, n: int = DEFAULT_READS, start: int = 1) -> list[Read]:
    """Read 1 of `n` spots from spot `start` on, via sra-tools `fastq-dump` (on PATH).

    Works on local .sra files and, remotely, on accessions: NCBI serves only the blobs
    covering the requested spots, so a slice from the middle of a run costs about the
    same as the head. Cached under $SEQSNIFF_CACHE when set.
    """
    cache = os.environ.get("SEQSNIFF_CACHE")
    path = Path(cache) / f"{Path(accession_or_path).name}.sra{start}.{n}.fq.gz" if cache else None
    if path and path.exists():
        return local_fastq(path, n)
    exe = shutil.which("fastq-dump")
    if exe is None:
        raise FileNotFoundError("fastq-dump is not on PATH")
    cmd = [
        exe,
        "-N",
        str(start),
        "-X",
        str(start + n - 1),
        "-Z",
        "--split-spot",
        "--readids",
        "--skip-technical",
        accession_or_path,
    ]
    res = subprocess.run(cmd, capture_output=True, text=True)
    for attempt in range(3):  # NCBI hiccups: retry with backoff
        if res.returncode == 0 or is_permanent(res.stderr):
            break
        time.sleep(5 * 2**attempt)
        res = subprocess.run(cmd, capture_output=True, text=True)
    if res.returncode != 0:
        raise RuntimeError(f"fastq-dump failed: {res.stderr.strip()[-200:]}")
    # Keep the first biological read of each spot (read 1; for 454, the read after the
    # technical key/linker reads, which --skip-technical drops).
    reads, seen = [], set()
    for r in parse_fastq(res.stdout.splitlines(), 4 * n):
        spot = r.name.split()[0].rsplit(".", 1)[0]
        if spot not in seen:
            seen.add(spot)
            reads.append(r)
    reads = reads[:n]
    if path and reads:
        path.parent.mkdir(parents=True, exist_ok=True)
        tmp = path.with_suffix(".part")
        with gzip.open(tmp, "wt") as fh:
            fh.writelines(f"@{r.name}\n{r.seq}\n+\n{r.qual}\n" for r in reads)
        tmp.rename(path)
    return reads


def ena_filereport(accession: str) -> list[dict[str, str]]:
    """ENA run metadata for a run, sample or study accession (one dict per run)."""
    q = urllib.parse.urlencode(
        {
            "accession": accession,
            "result": "read_run",
            "fields": ",".join(ENA_FIELDS),
            "format": "json",
        }
    )
    body = http_get(f"https://www.ebi.ac.uk/ena/portal/api/filereport?{q}")
    return json.loads(body) if body.strip() else []
