#!/bin/bash
#SBATCH --job-name=stepmap
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=16
#SBATCH --time=00:30:00
#SBATCH --output=logs/%x_%j.out
set -euo pipefail
export OMP_NUM_THREADS=${SLURM_CPUS_PER_TASK:-1}
export OMP_PLACES=cores
export OMP_PROC_BIND=close
BIN=${BIN:-engine/build/stepmap}
mkdir -p results logs
"$BIN" "$@" out=results/stepmap_${SLURM_JOB_ID:-local}.csv
