#!/usr/bin/env python
"""Run the existing single-gene SVM benchmark with cuML SVC."""

from __future__ import annotations

from pathlib import Path
import gc
import os
import sys


GENE_LEVEL_SRC = Path(__file__).resolve().parent
sys.path.insert(0, str(GENE_LEVEL_SRC))


def main() -> None:
    import gene_level_benchmarks as benchmark

    args = benchmark.parse_args()
    visible_devices = os.environ.get("CUDA_VISIBLE_DEVICES", "")
    if visible_devices == "NoDevFiles":
        raise RuntimeError("No CUDA GPU is visible")

    import cuml
    import cupy
    from cuml.svm import SVC as CuMLSVC
    if cupy.cuda.runtime.getDeviceCount() < 1:
        raise RuntimeError("No CUDA GPU is available")

    if "svm" not in args.models:
        raise ValueError("This wrapper requires 'svm' in --models")

    cache_size_mb = float(os.environ.get("GPU_SVM_CACHE_SIZE_MB", "8192"))

    original_make_model = benchmark.make_model

    def make_gpu_model(model_name, params, model_args, seed):
        if model_name == "svm":
            return benchmark.Pipeline(
                [
                    ("scale", benchmark.StandardScaler()),
                    (
                        "svm",
                        CuMLSVC(
                            C=params["C"],
                            class_weight="balanced",
                            cache_size=cache_size_mb,
                            output_type="numpy",
                        ),
                    ),
                ]
            )
        return original_make_model(model_name, params, model_args, seed)

    original_run_single_model = benchmark.run_single_model

    def run_single_model_with_cleanup(*run_args, **run_kwargs):
        try:
            return original_run_single_model(*run_args, **run_kwargs)
        finally:
            gc.collect()
            cupy.get_default_memory_pool().free_all_blocks()
            cupy.get_default_pinned_memory_pool().free_all_blocks()

    benchmark.make_model = make_gpu_model
    benchmark.run_single_model = run_single_model_with_cleanup
    benchmark.parse_args = lambda: args

    print("SVM backend: cuml.svm.SVC", flush=True)
    if "random_forest" in args.models:
        print("Random-forest backend: scikit-learn CPU", flush=True)
    print(f"cuML version: {cuml.__version__}", flush=True)
    print(f"CUDA_VISIBLE_DEVICES: {visible_devices}", flush=True)
    print(f"GPU SVC cache size: {cache_size_mb:g} MiB", flush=True)
    benchmark.main()


if __name__ == "__main__":
    main()
