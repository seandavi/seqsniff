#!/bin/bash
#SBATCH --job-name=seqsniff
#SBATCH --partition=acpu --qos=cpu-normal --nodes=1 --ntasks=1 --cpus-per-task=6 --mem=16G
#SBATCH --time=03:00:00 --signal=B:TERM@90
# E034: ten chunks one after another per array task, to stay well under the 1,000 submitted jobs per user.
#   sbatch --array=0-N%LEVEL worker.sbatch LIST     (N = ceil(lines / 10) - 1; run where chunk.sbatch is)
LIST=$1 PER=10 FIRST=$((SLURM_ARRAY_TASK_ID * 10)) RC=0
trap 'kill -TERM "$P" 2>/dev/null; wait "$P"; exit 5' TERM INT
for ((n = FIRST; n < FIRST + PER && n < $(wc -l < "$LIST"); n++)); do
  SLURM_ARRAY_TASK_ID=$n bash "$SLURM_SUBMIT_DIR/chunk.sbatch" "$LIST" & P=$!
  wait "$P"; r=$?
  [ $r -eq 3 ] && exit 3   # stop file
  [ $r -ne 0 ] && RC=$r    # this chunk stays undone; go on to the next
done
exit $RC
