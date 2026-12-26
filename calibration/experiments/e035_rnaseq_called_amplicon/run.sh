#!/bin/bash
# E035. Needs duckdb, network (omicidx) and the scan (E034):   run.sh RUN_DIR SEQSNIFF_BIN
set -euo pipefail
cd "$(dirname "$0")"
export RUN=$1
"$2" crosscheck "$RUN"/{chunks,retry}/[0-9][0-9][0-9][0-9][0-9].tsv -o crosscheck.tsv
secrets=$(mktemp -d); trap 'rm -rf crosscheck.tsv "$secrets"' EXIT
{ echo "SET secret_directory='$secrets'; INSTALL httpfs; LOAD httpfs;"; cat analyze.sql; } | duckdb -bail
