#!/bin/bash
#SBATCH --job-name=ssalign --partition=acpu --qos=cpu-normal --nodes=1 --ntasks=1 --cpus-per-task=8 --mem=40G --time=06:00:00
# E037: PER runs one after another on the node's disk; finished runs are skipped.
#   sbatch --array=0-N%20 align.sbatch RUNS.tsv OUTDIR PER     (submit from KIT)
set -uo pipefail
RUNS=$1 OUT=$2 PER=$3; mkdir -p "$OUT"
L=$(mktemp -d "$SLURM_SCRATCH/align.XXXX") || exit 4; trap 'rm -rf "$L"' EXIT; trap 'exit 5' TERM
mkdir -p "$L/home" "$L/tmp" "$L/ncbi"; rsync -a --exclude '*.mmi' "$SLURM_SUBMIT_DIR/" "$L/kit/" || exit 4
ln -s "$SLURM_SUBMIT_DIR"/ref/*.mmi "$L/kit/ref/"   # up to 20 GB each: read from shared scratch
sed "s|@LOCAL@|$L|" "$L/kit/sra-nocache.mkfg" > "$L/settings.mkfg"
export HOME=$L/home TMPDIR=$L/tmp NCBI_SETTINGS=$L/settings.mkfg
tail -n +2 "$RUNS" | awk -v t="$SLURM_ARRAY_TASK_ID" -v p="$PER" 'int((NR-1)/p)==t' | while IFS=$'\t' read -r run spots platform host; do
  [ -s "$OUT/$run.json" ] && continue
  rm -rf "$L/w"; mkdir "$L/w"; s=$SECONDS
  if python3 "$L/kit/align.py" "$run" "$spots" "$platform" "$host" "$L/kit" "$L/w" > "$L/o.json" 2> "$L/err" < /dev/null; then
    cp "$L/o.json" "$OUT/$run.part" && mv "$OUT/$run.part" "$OUT/$run.json"; echo "$run ok $((SECONDS - s)) s"
  else echo "$run FAILED"; tail -5 "$L/err"; fi
done
