"""Run seqsniff over a whole catalog of runs (e.g. the Olm Microbiome Repo, #22), resumably.

  corpus_run.py prepare RUNS.parquet STUDIES.parquet OUTDIR   # chunked metadata TSVs
  corpus_run.py run OUTDIR SEQSNIFF_BIN [READS]                # probe every chunk not done
  corpus_run.py retry OUTDIR SEQSNIFF_BIN                      # errored runs again, from ENA
  corpus_run.py collect OUTDIR                                 # one table: verdicts.parquet

`prepare` keeps open-access runs of active (not retired) studies and orders gut studies first, then the rest. `run` probes
each chunk with `--meta ... --source sra`, two chunks at a time (`-j 32` each), writing
chunks/NNNNN.tsv atomically, so killing and rerunning it resumes. A chunk where most runs
fail for reasons other than "not at NCBI" is assumed to be an outage: it is discarded
and retried after a pause. Needs
fastq-dump on PATH.

`retry` reads the runs NCBI couldn't serve from ENA instead. Most are recent ENA
submissions that NCBI hasn't mirrored yet ("item not found"), so another NCBI pass
would fail the same way. ENA needs `fastq_ftp`, which the catalog lacks, so the CLI looks
each run up in ENA itself, at a polite `-j 4`. `collect` merges chunks and retries, the
latest attempt winning, with a `source` column saying where the reads came from.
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
    n_chunks = 0
    for n_chunks, part in enumerate(d.iter_slices(CHUNK), start=1):
        part.select(META_COLS).write_csv(chunks / f"{n_chunks - 1:05d}.meta.tsv", separator="\t")
    d.select("run_accession", "study_accession", "gut", "body_site_primary").write_parquet(outdir / "runs.parquet")
    (outdir / "manifest.json").write_text(json.dumps(dict(
        runs_source=runs_pq, studies_source=studies_pq, prepared=dt.datetime.now().isoformat(timespec="seconds"),
        runs=d.height, gut_runs=int(d["gut"].sum()), chunks=n_chunks, chunk_size=CHUNK), indent=2))
    print(f"{d.height} runs ({int(d['gut'].sum())} gut) in {n_chunks} chunks")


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
            err = d["error"].fill_null("")
            failed = int((err != "").sum())
            # "item not found": the run isn't at NCBI (ENA-only; `retry` fetches it from ENA).
            # That's permanent, not an outage, so it doesn't count toward the outage test.
            transient = int(((err != "") & ~err.str.contains("item not found")).sum())
            if transient <= d.height / 2:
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


def read_tsvs(paths: list[Path]) -> pl.DataFrame:
    return pl.concat([pl.read_csv(p, separator="\t", infer_schema_length=0) for p in paths], how="diagonal")


def retry(outdir: Path, binary: str) -> None:
    rdir = outdir / "retry"
    rdir.mkdir(exist_ok=True)
    done = read_tsvs(sorted(rdir.glob("*.tsv")))["run_accession"].to_list() if any(rdir.glob("*.tsv")) else []
    d = read_tsvs(sorted((outdir / "chunks").glob("*[0-9].tsv")))
    todo = d.filter((pl.col("error").fill_null("") != "") & ~pl.col("run_accession").is_in(done))["run_accession"].to_list()
    print(f"{len(todo)} runs to retry from ENA", flush=True)
    for i in range(0, len(todo), 500):
        out = rdir / f"{len(done) + i:07d}.tsv"
        tmp = out.with_suffix(".tmp")
        with (outdir / "seqsniff.log").open("a") as lf:
            subprocess.run([binary, *todo[i : i + 500], "--source", "ena", "-j", "4", "-o", str(tmp)],
                           stderr=lf, check=False)
        if tmp.exists():
            tmp.rename(out)
        print(dt.datetime.now().isoformat(timespec="seconds"), out.name, flush=True)


def collect(outdir: Path) -> None:
    first = read_tsvs(sorted((outdir / "chunks").glob("*[0-9].tsv"))).with_columns(source=pl.lit("sra"))
    parts = [first]
    if any((outdir / "retry").glob("*.tsv")):
        parts.append(read_tsvs(sorted((outdir / "retry").glob("*.tsv"))).with_columns(source=pl.lit("ena")))
    d = (pl.concat(parts, how="diagonal")
         .with_columns(ok=pl.col("error").fill_null("") == "")
         # a successful attempt beats a failed one; among equals, the later attempt wins
         .with_row_index("_i").sort(["ok", "_i"]).unique("run_accession", keep="last").drop("_i", "ok"))
    for c in d.columns:  # numeric where every value parses; text stays text
        try:
            d = d.with_columns(pl.col(c).cast(pl.Float64))
        except pl.exceptions.InvalidOperationError:
            pass
    d.write_parquet(outdir / "verdicts.parquet")
    print(f"{d.height} runs, {int((d['error'].fill_null('') != '').sum())} still errored")


if __name__ == "__main__":
    cmd, *args = sys.argv[1:]
    if cmd == "prepare":
        prepare(args[0], args[1], Path(args[2]))
    elif cmd == "run":
        run(Path(args[0]), args[1], args[2] if len(args) > 2 else "3000")
    elif cmd == "retry":
        retry(Path(args[0]), args[1])
    elif cmd == "collect":
        collect(Path(args[0]))
    else:
        sys.exit(__doc__)
