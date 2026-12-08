#!/bin/bash

# Usage: bash src/gene_level_benchmark/run_gene_level.sh [extra args]
set -euo pipefail
ROOT="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")/../.." && pwd)"
cd "$ROOT"
exec "${PYTHON:-python}" "$ROOT/src/run_benchmarks.py" --benchmark single_gene --task all "$@"
