#!/bin/bash -l
#SBATCH --job-name=sim_boost_sweep
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --time=00:10:00
#SBATCH --output=logs/%x_%A_%a.out

set -euo pipefail

PARAMS=${1:?usage: sbatch --array=1-N engine/scripts/sweep.slurm params.txt [config]}
CONFIG=${2:-engine/configs/default.cfg}
BIN=${BIN:-engine/build/sim_boost}
JOB=${SLURM_ARRAY_JOB_ID:-local}
TASK=${SLURM_ARRAY_TASK_ID:?SLURM_ARRAY_TASK_ID is not set}

LINE=$(sed -n "${TASK}p" "$PARAMS")
[ -n "$LINE" ] || { echo "no line $TASK in $PARAMS" >&2; exit 1; }

OUT=results/${JOB}
mkdir -p "$OUT"
echo "task $TASK: $LINE"
# shellcheck disable=SC2086
"$BIN" "$CONFIG" $LINE out="$OUT/run_${TASK}.csv" > "$OUT/run_${TASK}.log"
tail -n 2 "$OUT/run_${TASK}.log"
