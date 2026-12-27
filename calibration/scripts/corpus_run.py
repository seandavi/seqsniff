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

`retry` reads the runs NCBI couldn't serve ("item not found") from ENA instead. Some are
recent ENA submissions NCBI hasn't mirrored; others aren't public anywhere (dbGaP).
ENA's portal is asked in bulk which runs have FASTQ; only those are fetched, at a polite
`-j 4`, and the rest are recorded as unavailable. `collect` merges chunks and retries, the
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


def outdir_slices(out: Path) -> Path:
    """Where a chunk's `--slices` table goes: next to chunks/ or retry/, e.g. slices/chunks-00000.tsv.
    Written before the chunk's own output is renamed into place, so a finished chunk has one."""
    d = out.parent.parent / "slices"
    d.mkdir(exist_ok=True)
    return d / f"{out.parent.name}-{out.name}"


def run_chunk(meta: Path, binary: str, reads: str, log: Path) -> str:
    out = meta.with_name(meta.name.replace(".meta.tsv", ".tsv"))
    tmp = out.with_suffix(".tmp")
    slices = outdir_slices(out)
    for attempt in range(4):
        t0 = time.monotonic()
        with log.open("a") as lf:
            subprocess.run([binary, "--meta", str(meta), "--source", "sra", "-j", str(JOBS), "-n", reads,
                            "-o", str(tmp), "--slices", str(slices)], stderr=lf, check=False)
        if tmp.exists():
            d = read_tsvs([tmp])
            err = d["error"].fill_null("")
            failed = int((err != "").sum())
            # "item not found": the run isn't at NCBI (ENA-only; `retry` fetches it from ENA).
            # "Access denied": dbGaP-controlled (e.g. TEDDY, ~22 chunks in a row).
            # Both are permanent, not an outage, so they don't count toward the outage test.
            transient = int(((err != "") & ~err.str.contains("item not found|Access denied")).sum())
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
    # seqsniff never quotes a field, so a quote is plain text (e.g. in an error message)
    return pl.concat([pl.read_csv(p, separator="\t", infer_schema_length=0, quote_char=None) for p in paths],
                     how="diagonal")


ENA_FIELDS = ["run_accession", "study_accession", "sample_accession", "library_strategy", "library_selection",
              "library_source", "instrument_platform", "instrument_model", "library_layout", "scientific_name",
              "sample_alias", "read_count", "base_count", "fastq_ftp"]
UNAVAILABLE = "not available: no public FASTQ at NCBI or ENA"


def ena_runs(accessions: list[str]) -> pl.DataFrame:
    """ENA metadata for many runs in one POST to the portal search (missing runs are left out)."""
    import io
    import urllib.parse
    import urllib.request

    from seqsniff_cal.reads import USER_AGENT

    body = urllib.parse.urlencode(dict(result="read_run", includeAccessions=",".join(accessions),
                                       fields=",".join(ENA_FIELDS), format="tsv", limit="0")).encode()
    req = urllib.request.Request("https://www.ebi.ac.uk/ena/portal/api/search", data=body,
                                 headers={"User-Agent": USER_AGENT})
    text = ""
    for attempt in range(6):
        try:
            with urllib.request.urlopen(req, timeout=300) as r:
                text = r.read().decode()
            break
        except OSError:
            if attempt == 5:
                raise
            time.sleep(10 * 2**attempt)
    if not text.strip():
        return pl.DataFrame(schema={c: pl.String for c in ENA_FIELDS})
    return pl.read_csv(io.StringIO(text), separator="\t", infer_schema_length=0, quote_char=None)


def retry(outdir: Path, binary: str) -> None:
    """Retry the runs NCBI couldn't serve, from ENA.

    Looks the errored runs up in ENA in bulk (1,000 per request), rather than letting the
    CLI ask once per run: about 50 requests instead of ~50k serial lookups. Runs ENA has
    no FASTQ for (e.g. dbGaP-controlled studies such as TEDDY, PRJNA416160, which the
    catalog lists as open) go to retry/unavailable.tsv and aren't fetched. The rest get
    `--meta` TSVs (with `fastq_ftp`, so the layout check works) and one CLI call each.
    """
    rdir = outdir / "retry"
    rdir.mkdir(exist_ok=True)
    metas = sorted(rdir.glob("*.meta.tsv"))
    if not metas:  # first time: plan the retry (deterministic, so resuming reuses it)
        d = read_tsvs(sorted((outdir / "chunks").glob("*[0-9].tsv")))
        todo = d.filter(pl.col("error").fill_null("") != "")["run_accession"].sort().to_list()
        print(f"{len(todo):,} errored runs; asking ENA which have FASTQ", flush=True)
        found = []
        for i in range(0, len(todo), 1000):
            found.append(ena_runs(todo[i : i + 1000]))
            time.sleep(1)
        ena = pl.concat(found).filter(pl.col("fastq_ftp").fill_null("") != "").unique("run_accession")
        missing = sorted(set(todo) - set(ena["run_accession"]))
        pl.DataFrame({"run_accession": missing}, schema={"run_accession": pl.String}).write_csv(
            rdir / "unavailable.tsv", separator="\t")
        for n, part in enumerate(ena.sort("run_accession").iter_slices(500)):
            part.select(ENA_FIELDS).write_csv(rdir / f"{n:05d}.meta.tsv", separator="\t", quote_style="never")
        metas = sorted(rdir.glob("*.meta.tsv"))
        print(f"{ena.height:,} runs to fetch from ENA in {len(metas)} chunks; {len(missing):,} unavailable", flush=True)
    for meta in metas:
        out = meta.with_name(meta.name.replace(".meta.tsv", ".tsv"))
        if out.exists():
            continue
        tmp = out.with_suffix(".tmp")
        with (outdir / "seqsniff.log").open("a") as lf:
            subprocess.run([binary, "--meta", str(meta), "--source", "ena", "-j", "4", "-o", str(tmp),
                            "--slices", str(outdir_slices(out))],
                           stderr=lf, check=False)
        if tmp.exists():
            tmp.rename(out)
        print(dt.datetime.now().isoformat(timespec="seconds"), out.name, flush=True)


def collect(outdir: Path) -> None:
    first = read_tsvs(sorted((outdir / "chunks").glob("*[0-9].tsv"))).with_columns(source=pl.lit("sra"))
    parts = [first]
    retried = sorted((outdir / "retry").glob("*[0-9].tsv"))  # not *.meta.tsv or unavailable.tsv
    if retried:
        parts.append(read_tsvs(retried).with_columns(source=pl.lit("ena")))
    d = (pl.concat(parts, how="diagonal")
         .with_columns(ok=pl.col("error").fill_null("") == "")
         # a successful attempt beats a failed one; among equals, the later attempt wins
         .with_row_index("_i").sort(["ok", "_i"]).unique("run_accession", keep="last").drop("_i", "ok"))
    gone = outdir / "retry" / "unavailable.tsv"
    if gone.exists():  # say why these have no verdict, instead of fastq-dump's message
        miss = pl.read_csv(gone, separator="\t")["run_accession"].implode()
        d = d.with_columns(error=pl.when(pl.col("run_accession").is_in(miss) & (pl.col("error").fill_null("") != ""))
                           .then(pl.lit(UNAVAILABLE)).otherwise(pl.col("error")))
    for c in d.columns:  # numeric where every value parses; text stays text
        try:
            d = d.with_columns(pl.col(c).cast(pl.Float64))
        except pl.exceptions.InvalidOperationError:
            pass
    d.write_parquet(outdir / "verdicts.parquet")
    parts = sorted((outdir / "slices").glob("*.tsv"))
    if parts:  # every sample's features, for recalculating verdicts and tiers
        # diagonal: chunks written before 0.2.2 have no start_counts columns
        pl.concat([pl.scan_csv(p, separator="\t", infer_schema=False, quote_char=None) for p in parts],
                  how="diagonal").sink_parquet(outdir / "slices.parquet")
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
