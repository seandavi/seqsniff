#!/bin/bash
# After each survey (E026, then E028's two parts) finishes on 0.3.1: apply the frozen 0.3.2 rule, and redo
# E026's summary tables. Safe to rerun; finished steps are skipped.
#   finish.sh ROOT     (run from calibration/, fastq-dump on PATH)
set -uo pipefail
ROOT=$1
BIN=$ROOT/bin-0.3.2/seqsniff
exec 9> "$ROOT/finish.lock"
flock -n 9 || { echo "already running" >&2; exit 1; }
for name in olm-2026-12-23-v0.2.1 vertebrates-v0.2.1 vertebrates-amplicon-v0.2.1; do
  RUN=$ROOT/$name
  [ -e "$RUN/finished-0.3.2" ] && continue
  echo "$(date -Is) waiting for $name"
  until grep -q ' done$' "$RUN/pipeline.log"; do sleep 300; done
  for try in 1 2 3; do
    uv run python scripts/refresh_its2.py "$RUN" "$BIN" && break
    [ "$try" = 3 ] && { echo "$(date -Is) $name: refresh FAILED"; exit 1; }
    sleep 600
  done
  if [[ $name == olm-* ]]; then
    uv run python experiments/e013_corpus/run.py "$RUN" "$ROOT/olm/catalog_runs.parquet" \
      "$ROOT/partie/SRA_Metagenome_Types.tsv" "$RUN/e026_corpus_v2" || { echo "$(date -Is) summary FAILED"; exit 1; }
  fi
  touch "$RUN/finished-0.3.2"
  echo "$(date -Is) $name finished on 0.3.2"
done
echo "$(date -Is) all done"
