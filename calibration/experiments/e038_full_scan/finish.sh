#!/bin/bash
# E038 wrap-up, run hourly by pi-sched job seqsniff-e038-wrapup. Copies finished chunks from Alpine (read-only there);
# once all of them are here and verified: the ENA retry, then one table. Every step resumes. Pauses its job when done.
set -euo pipefail
C=/data/davsean/seqsniff-corpus PART=rest-v0.3.2 JOB=seqsniff-e038-wrapup
RUN=$C/$PART REMOTE=/scratch/alpine/seda0001_amc/seqsniff-survey/$PART
export PATH=/data/davsean/tools/sratoolkit/bin:$HOME/.local/bin:/usr/bin:/bin TMPDIR=/dev/shm/seqsniff-tmp
export UV_CACHE_DIR=/data/davsean/uv-cache UV_PROJECT_ENVIRONMENT=$C/venv-0.3.2 PYTHONPATH=$C/src-0.3.2/calibration/src
SSH="ssh -o BatchMode=yes -o ConnectTimeout=30 -o ServerAliveInterval=30 -o LogLevel=ERROR"
PY=$C/venv-0.3.2/bin/python CR=$C/src-0.3.2/calibration/scripts/corpus_run.py
say() { echo "$(date -Is) $*"; }
umask 027; mkdir -p "$TMPDIR"
exec 9> "$RUN/finish.lock"; flock -n 9 || { say "already running"; exit 0; }
if [ -e "$RUN/finished-0.3.2" ]; then say "already finished"; pi-sched pause $JOB > /dev/null; exit 0; fi

sync() { # extra rsync options; a chunk's own table is written last on Alpine, so chunks go first here
  for d in chunks slices fetch; do
    rsync -rtz --chmod=D750,F640 --exclude='*.meta.tsv' --exclude='*.part.*' "$@" -e "$SSH" "alpine:$REMOTE/$d/" "$RUN/$d/" 2> "$TMPDIR/rsync.err" ||
      { grep -v '^#' "$TMPDIR/rsync.err" | tail -5; return 1; }
  done
}
verify() { "$PY" - "$RUN" <<'E'
import sys
from pathlib import Path
run = Path(sys.argv[1])
ids = lambda f: [l.split("\t", 1)[0] for l in f.read_text().split("\n")[1:] if l]
metas = sorted((run / "chunks").glob("*.meta.tsv")); done = runs = 0; bad = []
for m in metas:
    n = m.name.removesuffix(".meta.tsv"); out = run / "chunks" / f"{n}.tsv"
    if not out.exists():
        continue
    want = ids(m); done += 1; runs += len(want)
    if sorted(ids(out)) != sorted(want) or not (run / "slices" / f"chunks-{n}.tsv").exists():
        bad.append(n)
print(f"{done} of {len(metas)} chunks here, {runs:,} runs; wrong or incomplete: {bad or 'none'}")
sys.exit(1 if bad else 0 if done == len(metas) else 10)
E
}
if [ ! -e "$RUN/copied" ]; then
  sync || { sleep 60; sync; } || { sleep 300; sync; } || { say "can't copy from Alpine"; exit 1; }
  rc=0; verify || rc=$?
  [ $rc -eq 10 ] && { say "scan not finished yet; trying again next hour"; exit 0; }
  [ $rc -eq 0 ] || { say "copied chunks don't match their run lists"; exit 1; }
  say "all chunks here; comparing checksums with Alpine"
  sync -nc --out-format='DIFFERS %n' > "$TMPDIR/differs"
  if grep -q 'DIFFERS .*[^/]$' "$TMPDIR/differs"; then head "$TMPDIR/differs"; exit 1; fi
  touch "$RUN/copied"; say "copied and verified"
fi

cd "$C/src-0.3.2/calibration"
say "ENA retry"; rc=0
timeout 11h "$PY" scripts/corpus_run.py retry "$RUN" "$C/bin-0.3.2/seqsniff" || rc=$?
[ $rc -eq 124 ] && { say "ENA retry paused at 11 h; it goes on next hour"; exit 0; }
[ $rc -eq 0 ] || { say "ENA retry failed ($rc)"; exit 1; }
for m in "$RUN"/retry/*.meta.tsv; do # the retry doesn't check the CLI's exit code
  [ -e "$m" ] || continue; o=${m%.meta.tsv}.tsv
  [ "$(wc -l < "$m")" = "$( [ -e "$o" ] && wc -l < "$o")" ] || { say "incomplete retry chunk: $o"; exit 1; }
done
say "collect"; "$PY" "$CR" collect "$RUN"
"$PY" - "$RUN" <<'E'
import sys
import polars as pl
r = sys.argv[1]; d = pl.read_parquet(f"{r}/verdicts.parquet", columns=["run_accession", "verdict", "error"])
want = pl.scan_parquet(f"{r}/todo.parquet").select(pl.len()).collect().item()
assert d.height == want == d["run_accession"].n_unique(), (d.height, want)
print(d.filter(pl.col("error").fill_null("") == "").group_by("verdict").len().sort("len", descending=True).rows())
E
touch "$RUN/finished-0.3.2"; say "all finished"
pi-sched pause $JOB > /dev/null
