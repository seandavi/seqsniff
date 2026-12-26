#!/bin/bash
#SBATCH --job-name=seqsniff
#SBATCH --partition=acpu --qos=cpu-normal --nodes=1 --ntasks=1 --cpus-per-task=6 --mem=16G
#SBATCH --time=01:00:00 --signal=B:TERM@60
# E034: one survey chunk (2,000 runs) per array task, on the node's own disk; only results reach shared scratch.
#   sbatch --array=0-N%LEVEL chunk.sbatch LIST [TOGETHER]
# LIST has one PART/CHUNK per line (e.g. vertebrates-v0.2.1/00012); array task i does line i+1.
# TOGETHER: wait (up to 20 min) until that many tasks have started, so a step runs at its full level.
# A finished chunk is skipped, so resubmitting a list resumes it. `touch ROOT/STOP` stops every task.
set -uo pipefail
umask 027
ROOT=/scratch/alpine/$USER/seqsniff-survey
LIST=$1 TOGETHER=${2:-0} JOBS=32
MAX_FAIL_PCT=5 MIN_FETCHES=300   # failed fetches (not "no such run") that stop the whole scan
MAX_BLOCKS=3                     # answers that look like a block (403, 429, refused) that stop it
IFS=/ read -r PART ID < <(sed -n "$((SLURM_ARRAY_TASK_ID + 1))p" "$LIST")
[ -n "${ID:-}" ] || { echo "no line $SLURM_ARRAY_TASK_ID in $LIST"; exit 2; }
OUT=$ROOT/$PART
say() { echo "$(date -Is) $PART/$ID $*"; }
stop_all() { say "STOP: $*" | tee -a "$ROOT/STOP"; }
[ -e "$ROOT/STOP" ] && { say "stop file present"; exit 3; }
[ -e "$OUT/chunks/$ID.tsv" ] && { say "already done"; exit 0; }

# The node's disk: set, really local, with room. Otherwise fail.
BASE=${SLURM_SCRATCH:-}
[ -d "$BASE" ] && [ -w "$BASE" ] || { say "SLURM_SCRATCH unusable: '$BASE'"; exit 4; }
FS=$(stat -f -c %T "$BASE") FREE=$(df -Pk "$BASE" | awk 'NR==2 {print int($4 / 1048576)}')
say "node $(hostname -s) scratch $BASE ($FS, $FREE GB free)"
case $FS in xfs | ext* | btrfs) ;; *) say "not a local disk: $FS"; exit 4 ;; esac
[ "$FREE" -ge 10 ] || { say "under 10 GB free"; exit 4; }
L=$(mktemp -d "$BASE/seqsniff.XXXXXX") || exit 4
PID=
trap '[ -n "$PID" ] && kill "$PID" 2>/dev/null; cd /; rm -rf "$L"' EXIT
trap 'say "terminated"; exit 5' TERM INT

cp -a "$ROOT/kit" "$L/kit" && cp "$OUT/chunks/$ID.meta.tsv" "$L/meta.tsv" || exit 4
mkdir -p "$L/home" "$L/tmp" "$L/ncbi"
sed "s|@LOCAL@|$L|" "$L/kit/sra-nocache.mkfg" > "$L/settings.mkfg"
export HOME=$L/home TMPDIR=$L/tmp NCBI_SETTINGS=$L/settings.mkfg
export SRA_BIN=$L/kit/sra/bin FETCH_LOG=$L/fetch.tsv PATH=$L/kit/shim:/usr/bin:/bin
cd "$L" || exit 4; : > "$FETCH_LOG"

if [ "$TOGETHER" -gt 0 ]; then
  R=$ROOT/ready/$SLURM_ARRAY_JOB_ID; mkdir -p "$R"; touch "$R/$SLURM_ARRAY_TASK_ID"
  for _ in $(seq 240); do [ "$(ls "$R" | wc -l)" -ge "$TOGETHER" ] && break; sleep 5; done
  say "$(ls "$R" | wc -l) of $TOGETHER tasks ready"
fi

T0=$SECONDS CACHES=0
kit/seqsniff --meta meta.tsv --source sra -j $JOBS -n 3000 -o out.tsv --slices slices.tsv 2> seqsniff.log &
PID=$!
while kill -0 $PID 2>/dev/null; do
  sleep 5
  CACHES=$((CACHES + $(find "$L" \( -name '*.cache' -o -name '*.sra*' \) -not -path "$L/kit/*" 2>/dev/null | wc -l)))
  [ -e "$ROOT/STOP" ] && { say "stopped by the stop file"; exit 3; }
  # columns: start end exit-code run message
  read -r N BAD BLOCK < <(awk -F'\t' '{n++} $3 != 0 && $5 !~ /item not found|Access denied/ {b++
      if ($5 ~ /[^0-9A-Za-z.](403|429)[^0-9]|[Ff]orbidden|[Tt]oo [Mm]any|refused/) k++} END {print n+0, b+0, k+0}' "$FETCH_LOG")
  [ "$BLOCK" -ge $MAX_BLOCKS ] && WHY="looks blocked ($BLOCK of $N fetches)"
  [ "$N" -ge $MIN_FETCHES ] && [ $((BAD * 100)) -gt $((N * MAX_FAIL_PCT)) ] && WHY="$BAD of $N fetches failed"
  if [ -n "${WHY:-}" ]; then
    stop_all "$WHY"; mkdir -p "$ROOT/stopped"; cp "$FETCH_LOG" "$ROOT/stopped/$PART-$ID.fetch.tsv"; exit 3
  fi
done
wait $PID; RC=$?; PID=
ROWS=$(($(wc -l < out.tsv) - 1)) WANT=$(($(wc -l < meta.tsv) - 1))
ERRS=$(awk -F'\t' 'NR==1 {for (i=1; i<=NF; i++) if ($i=="error") c=i; next} $c != "" {e++
    if ($c !~ /item not found|Access denied/) t++} END {print e+0, t+0}' out.tsv)
say "exit $RC, $ROWS of $WANT runs, errors (all, transient): $ERRS, $((SECONDS - T0)) s, $N fetches, $BAD failed, cache files seen: $CACHES"
echo "left on the node outside the kit:"; find "$L" -type f -not -path "$L/kit/*" -printf '%s %P\n'
[ $RC -eq 0 ] && [ "$ROWS" -eq "$WANT" ] || { tail -5 seqsniff.log; exit 6; }

# Side files first, the chunk's own table last: a finished chunk always has its slices.
gzip -c "$FETCH_LOG" > fetch.gz
put() { cp "$1" "$2.part.$SLURM_JOB_ID" && mv "$2.part.$SLURM_JOB_ID" "$2"; }
mkdir -p "$OUT/slices" "$OUT/fetch"
put fetch.gz "$OUT/fetch/$ID.tsv.gz" && put slices.tsv "$OUT/slices/chunks-$ID.tsv" && put out.tsv "$OUT/chunks/$ID.tsv" || exit 7
say "copied"
