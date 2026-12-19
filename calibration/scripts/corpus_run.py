"""Run seqsniff over a whole catalog of runs (e.g. the Olm Microbiome Repo, #22), resumably.

  corpus_run.py prepare RUNS.parquet STUDIES.parquet OUTDIR   # chunked metadata TSVs
  corpus_run.py run OUTDIR SEQSNIFF_BIN [READS]                # probe every chunk not done

`prepare` keeps open-access runs of active (not retired) studies and orders gut studies first, then the rest. `run` probes
each chunk with `--meta ... --source sra`, two chunks at a time (`-j 32` each), writing
chunks/NNNNN.tsv atomically, so killing and rerunning it resumes. A chunk where most runs
fail is assumed to be an outage: it is discarded and retried after a pause. Needs
fastq-dump on PATH.
"""

import concurrent.futures as cf
import datetime as dt
import json
import subprocess
import sys
import time
from pathlib import Path

import polars as pl

CHUNK = 2000
WORKERS, JOBS = 2, 32  # 64 concurrent fetches in all: E011's limit; retries + outage pauses
META_COLS = ["run_accession", "study_accession", "sample_accession", "library_strategy",
             "library_selection", "library_source", "instrument_platform", "instrument_model",
             "library_layout", "read_count", "base_count"]


def prepare(runs_pq: str, studies_pq: str, outdir: Path) -> None:
    runs = pl.read_parquet(runs_pq)
    studies = (pl.read_parquet(studies_pq).filter(pl.col("release_retired").is_null())
               .select("study_accession", "access", "body_site_primary").unique("study_accession"))
    d = (runs.join(studies, on="study_accession", how="inner")  # drops retired studies
         .filter(pl.col("access").fill_null("open") != "controlled")
         .with_columns(gut=(pl.col("body_site_primary") == "gut_stool").fill_null(False),
                       read_count=pl.col("read_count").cast(pl.Int64),
                       base_count=pl.col("base_count").cast(pl.Int64))
         .sort(["gut", "study_accession", "run_accession"], descending=[True, False, False]))
    chunks = outdir / "chunks"
    chunks.mkdir(parents=True, exist_ok=True)
    for i, part in enumerate(d.iter_slices(CHUNK)):
        part.select(META_COLS).write_csv(chunks / f"{i:05d}.meta.tsv", separator="\t")
    d.select("run_accession", "study_accession", "gut", "body_site_primary").write_parquet(outdir / "runs.parquet")
    (outdir / "manifest.json").write_text(json.dumps(dict(
        runs_source=runs_pq, studies_source=studies_pq, prepared=dt.datetime.now().isoformat(timespec="seconds"),
        runs=d.height, gut_runs=int(d["gut"].sum()), chunks=i + 1, chunk_size=CHUNK), indent=2))
    print(f"{d.height} runs ({int(d['gut'].sum())} gut) in {i + 1} chunks")


def run_chunk(meta: Path, binary: str, reads: str, log: Path) -> str:
    out = meta.with_name(meta.name.replace(".meta.tsv", ".tsv"))
    tmp = out.with_suffix(".tmp")
    for attempt in range(4):
        t0 = time.monotonic()
        with log.open("a") as lf:
            subprocess.run([binary, "--meta", str(meta), "--source", "sra", "-j", str(JOBS), "-n", reads,
                            "-o", str(tmp)], stderr=lf, check=False)
        if tmp.exists():
            d = pl.read_csv(tmp, separator="\t", infer_schema_length=0)
            failed = int((d["error"].fill_null("") != "").sum())
            if failed <= d.height / 2:
                tmp.rename(out)
                return f"{out.name}: {d.height} runs, {failed} errors, {time.monotonic() - t0:.0f} s"
        msg = f"{meta.name}: attempt {attempt + 1} looks like an outage; pausing"
        with log.open("a") as lf:
            print(msg, file=lf, flush=True)
        tmp.unlink(missing_ok=True)
        time.sleep(600 * (attempt + 1))
    return f"{meta.name}: gave up after 4 attempts"


def run(outdir: Path, binary: str, reads: str) -> None:
    version = subprocess.run([binary, "--version"], capture_output=True, text=True).stdout.strip()
    m = json.loads((outdir / "manifest.json").read_text())
    m.update(seqsniff=version, reads=int(reads), source="sra")
    (outdir / "manifest.json").write_text(json.dumps(m, indent=2))
    todo = [p for p in sorted((outdir / "chunks").glob("*.meta.tsv"))
            if not p.with_name(p.name.replace(".meta.tsv", ".tsv")).exists()]
    log = outdir / "seqsniff.log"
    print(f"{len(todo)} chunks to do", flush=True)
    with cf.ThreadPoolExecutor(WORKERS) as ex:
        for msg in ex.map(lambda p: run_chunk(p, binary, reads, log), todo):
            print(dt.datetime.now().isoformat(timespec="seconds"), msg, flush=True)


if __name__ == "__main__":
    cmd, *args = sys.argv[1:]
    if cmd == "prepare":
        prepare(args[0], args[1], Path(args[2]))
    elif cmd == "run":
        run(Path(args[0]), args[1], args[2] if len(args) > 2 else "3000")
    else:
        sys.exit(__doc__)
