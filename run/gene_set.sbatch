#!/bin/bash
#SBATCH --array=0-95
#SBATCH --cpus-per-task=8
#SBATCH --mem=64G
#SBATCH --time=2-00:00:00

# Launch from the repo root: sbatch run/gene_set.sbatch [extra args]
set -euo pipefail
ROOT="${SLURM_SUBMIT_DIR}"
cd "$ROOT"
exec "${PYTHON:-python}" "$ROOT/src/run_benchmarks.py" \
  --benchmark gene_set --task all \
  --array-index "${SLURM_ARRAY_TASK_ID}" \
  --n-jobs "${SLURM_CPUS_PER_TASK:-8}" --backend cpu "$@"
