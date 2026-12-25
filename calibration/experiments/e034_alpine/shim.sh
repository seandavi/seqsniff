#!/bin/bash
# Stands in for vdb-dump and fastq-dump: runs the real one and logs start, end, exit code, run and error.
e=$(mktemp -p "$TMPDIR"); t0=$EPOCHREALTIME; m=
"$SRA_BIN/${0##*/}" "$@" 2> "$e"; rc=$?
[ $rc -ne 0 ] && m=$(tail -c 600 "$e" | tr '\t\n' '  ')
printf '%s\t%s\t%s\t%s\t%s\n' "$t0" "$EPOCHREALTIME" $rc "${*: -1}" "$m" >> "$FETCH_LOG"
cat "$e" >&2; rm -f "$e"; exit $rc
