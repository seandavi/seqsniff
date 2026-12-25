#!/bin/bash
# Stands in for vdb-dump and fastq-dump. Reads a run straight from the SRA Open Data bucket, without asking
# NCBI's locate service where it is; asks only when the bucket doesn't have the run. Logs every attempt:
# start, end, exit code, run, route and error.
tool=${0##*/} run=${*: -1} e=$(mktemp -p "$TMPDIR")
attempt() {  # ROUTE COMMAND...
  local route=$1 t0 m=; shift; t0=$(date +%s.%N)
  "$@" 2> "$e"; rc=$?
  [ $rc -ne 0 ] && m=$(tail -c 600 "$e" | tr '\t\n' '  ')
  printf '%s\t%s\t%s\t%s\t%s %s\n' "$t0" "$(date +%s.%N)" $rc "$run" "$route" "$m" >> "$FETCH_LOG"
}
if [[ $run =~ ^[SED]RR[0-9]+$ ]]; then
  # a missing run fails before it prints anything, so the fallback can't mix two outputs
  attempt s3 "$SRA_BIN/$tool-orig.3.4.1" "${@:1:$#-1}" "https://sra-pub-run-odp.s3.amazonaws.com/sra/$run/$run"
  grep -q 'item not found' "$e" && attempt locate "$SRA_BIN/$tool" "$@"
else
  attempt locate "$SRA_BIN/$tool" "$@"
fi
cat "$e" >&2; rm -f "$e"; exit $rc
