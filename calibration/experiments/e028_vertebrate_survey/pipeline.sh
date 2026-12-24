#!/bin/bash
# E028: probe the chunks in ROOT/RUN once the run in ROOT/AFTER has finished. Resumes.
#   pipeline.sh ROOT [RUN AFTER]     (run from calibration/, fastq-dump on PATH)
# Part 1 is the default. Then E026's recount: `ROOT catalog-recount-v0.2.2 vertebrates-v0.2.1`,
# and part 2: `ROOT vertebrates-amplicon-v0.2.1 catalog-recount-v0.2.2`.
set -euo pipefail
ROOT=$1
RUN=$ROOT/${2:-vertebrates-v0.2.1}
BIN=$ROOT/bin-0.2.2/seqsniff
AFTER=$ROOT/${3:-olm-2026-12-23-v0.2.1}
exec 9> "$RUN/pipeline.lock"
flock -n 9 || { echo "already running" >&2; exit 1; }
echo "$(date -Is) waiting for $AFTER (one job at a time: E011's limit is 64 fetches)"
until grep -q ' done$' "$AFTER/pipeline.log"; do sleep 300; done
PY=(uv run python)
step() { echo "$(date -Is) $1"; shift; "$@"; }
step probe "${PY[@]}" scripts/corpus_run.py run "$RUN" "$BIN" 3000
step retry "${PY[@]}" scripts/corpus_run.py retry "$RUN" "$BIN"
step collect "${PY[@]}" scripts/corpus_run.py collect "$RUN"
echo "$(date -Is) done"
