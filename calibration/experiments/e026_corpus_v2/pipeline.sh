#!/bin/bash
# E026: E013's survey again with seqsniff 0.2.0. Every step resumes; rerun after a crash.
#   pipeline.sh ROOT     (run from calibration/, fastq-dump on PATH)
# ROOT holds olm/ (catalog parquets), partie/, bin-0.2.0/seqsniff (pinned) and the run dir.
set -euo pipefail
ROOT=$1
RUN=$ROOT/olm-2026-12-23-v0.2.0
BIN=$ROOT/bin-0.2.0/seqsniff
exec 9> "$RUN/pipeline.lock"
flock -n 9 || { echo "already running" >&2; exit 1; }
PY=(uv run python)
step() { echo "$(date -Is) $1"; shift; "$@"; }
step probe "${PY[@]}" scripts/corpus_run.py run "$RUN" "$BIN" 3000
step retry "${PY[@]}" scripts/corpus_run.py retry "$RUN" "$BIN"
step collect "${PY[@]}" scripts/corpus_run.py collect "$RUN"
mkdir -p "$RUN/e026_corpus_v2"   # copy the tables from here into the experiment folder
step summary "${PY[@]}" experiments/e013_corpus/run.py "$RUN" "$ROOT/olm/catalog_runs.parquet" \
  "$ROOT/partie/SRA_Metagenome_Types.tsv" "$RUN/e026_corpus_v2"
echo "$(date -Is) done"
