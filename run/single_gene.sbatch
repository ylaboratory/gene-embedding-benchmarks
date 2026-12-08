#!/bin/bash
#SBATCH --array=0-95%15
#SBATCH --cpus-per-task=8
#SBATCH --mem=64G
#SBATCH --gres=gpu:1
#SBATCH --time=2-00:00:00

# Launch from the repo root: sbatch run/single_gene.sbatch [extra args]
set -euo pipefail
ROOT="${SLURM_SUBMIT_DIR}"
cd "$ROOT"
export GPU_SVM_CACHE_SIZE_MB=${GPU_SVM_CACHE_SIZE_MB:-2048}
exec "${PYTHON:-python}" "$ROOT/src/run_benchmarks.py" \
  --benchmark single_gene --task all \
  --array-index "${SLURM_ARRAY_TASK_ID}" \
  --n-jobs "${SLURM_CPUS_PER_TASK:-8}" --backend gpu "$@"
