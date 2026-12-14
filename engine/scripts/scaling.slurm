#!/bin/bash
#SBATCH --job-name=scaling
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=16
#SBATCH --exclusive
#SBATCH --time=00:30:00
#SBATCH --output=logs/%x_%j.out
set -euo pipefail
export OMP_PLACES=cores
export OMP_PROC_BIND=close
engine/scripts/scaling.sh "${SLURM_CPUS_PER_TASK:-1}" "$@"
