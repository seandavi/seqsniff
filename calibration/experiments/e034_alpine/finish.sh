#!/bin/bash
# E034, after the Alpine results are copied into ROOT: retry the runs NCBI doesn't have from ENA, then build
# one table per survey. Resumes.   finish.sh ROOT     (run from calibration/, sra-tools on PATH)
set -euo pipefail
ROOT=$1 BIN=$1/bin-0.3.2/seqsniff
for name in vertebrates-v0.2.1 vertebrates-amplicon-v0.2.1; do
  RUN=$ROOT/$name
  [ -e "$RUN/finished-0.3.2" ] && continue
  echo "$(date -Is) $name retry"
  uv run python scripts/corpus_run.py retry "$RUN" "$BIN"
  echo "$(date -Is) $name collect"
  uv run python scripts/corpus_run.py collect "$RUN"
  touch "$RUN/finished-0.3.2"
done
echo "$(date -Is) all finished"
