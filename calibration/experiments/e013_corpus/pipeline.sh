#!/bin/bash
# E013 end to end, after (or while) the corpus run goes: wait for it, finish it, retry
# errors from ENA, merge, summarize, select candidates, cache their reads.
# Every step resumes, so rerunning this after a crash or reboot is safe.
#
#   pipeline.sh ROOT [PID]
#
# ROOT holds olm/ (catalog parquets), partie/ (PARTIE's files), olm-2026-12-19/ (the run)
# and bin/seqsniff (the pinned binary). PID: a running `corpus_run.py run` to wait for.
# Needs fastq-dump on PATH and SEQSNIFF_CACHE set. Run from calibration/.
set -euo pipefail
ROOT=$1
RUN=$ROOT/olm-2026-12-19
PY=(uv run python)
log() { echo "$(date -Is) $*"; }

if [ -n "${2:-}" ]; then
  log "waiting for corpus run (pid $2)"
  while kill -0 "$2" 2>/dev/null; do sleep 300; done
fi
log "finishing any chunks left (no-op if all done)"
"${PY[@]}" scripts/corpus_run.py run "$RUN" "$ROOT/bin/seqsniff" 3000
log "retrying errored runs from ENA"
"${PY[@]}" scripts/corpus_run.py retry "$RUN" "$ROOT/bin/seqsniff"
log "collecting"
"${PY[@]}" scripts/corpus_run.py collect "$RUN"
A=("$RUN" "$ROOT/olm/catalog_runs.parquet" "$ROOT/partie/SRA_Metagenome_Types.tsv")
log "summary"
"${PY[@]}" experiments/e013_corpus/run.py "${A[@]}"
log "selecting candidates"
"${PY[@]}" experiments/e013_corpus/select.py "${A[@]}"
log "caching candidate reads"
"${PY[@]}" experiments/e013_corpus/prefetch.py
log "done"
