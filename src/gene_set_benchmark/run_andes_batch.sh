#!/bin/bash

# Usage: bash src/gene_set_benchmark/run_andes_batch.sh [extra args]
set -euo pipefail
ROOT="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")/../.." && pwd)"
cd "$ROOT"
exec "${PYTHON:-python}" "$ROOT/src/run_benchmarks.py" --benchmark gene_set --task all "$@"
