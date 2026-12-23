#!/bin/bash
# E028: probe the runs in vertebrates-v0.2.0/todo.parquet once E026 has finished. Resumes.
#   pipeline.sh ROOT     (run from calibration/, fastq-dump on PATH)
set -euo pipefail
ROOT=$1
RUN=$ROOT/vertebrates-v0.2.0
BIN=$ROOT/bin-0.2.0/seqsniff
E026=$ROOT/olm-2026-12-23-v0.2.0
exec 9> "$RUN/pipeline.lock"
flock -n 9 || { echo "already running" >&2; exit 1; }
echo "$(date -Is) waiting for E026 (one job at a time: E011's limit is 64 fetches)"
until grep -q ' done$' "$E026/pipeline.log"; do sleep 300; done
PY=(uv run python)
step() { echo "$(date -Is) $1"; shift; "$@"; }
step probe "${PY[@]}" scripts/corpus_run.py run "$RUN" "$BIN" 3000
step retry "${PY[@]}" scripts/corpus_run.py retry "$RUN" "$BIN"
step collect "${PY[@]}" scripts/corpus_run.py collect "$RUN"
echo "$(date -Is) done"
