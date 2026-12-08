#!/bin/bash

# Usage: bash src/gene_pair_benchmark/run_gene_pair.sh [extra args]
set -euo pipefail
ROOT="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")/../.." && pwd)"
cd "$ROOT"
exec "${PYTHON:-python}" "$ROOT/src/run_benchmarks.py" --benchmark gene_pair --task all "$@"
