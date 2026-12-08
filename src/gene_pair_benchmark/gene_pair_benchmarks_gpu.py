#!/usr/bin/env python
"""Run the gene-pair benchmark with GPU SVM and MLP implementations.

SVC is replaced with its cuML equivalent and MLP with a PyTorch CUDA
implementation. Random forest, StandardScaler, nested CV, metrics, confidence
intervals, filenames, and result schemas use the existing implementation.
"""

from __future__ import annotations

import gc
import os


def main() -> None:
    import gene_pair_benchmarks as benchmark

    args = benchmark.parse_args()
    visible_devices = os.environ.get("CUDA_VISIBLE_DEVICES", "")
    if visible_devices == "NoDevFiles":
        raise RuntimeError("No CUDA GPU is visible")

    import cuml
    import cupy
    import torch
    from cuml.svm import SVC as CuMLSVC
    from torch_mlp_classifier import TorchMLPClassifier

    if cupy.cuda.runtime.getDeviceCount() < 1:
        raise RuntimeError("No CUDA GPU is available")
    if args.n_jobs < 1:
        raise ValueError("--n-jobs must be at least 1")

    rf_n_jobs = args.n_jobs
    svm_cache_size_mb = float(
        os.environ.get("GPU_SVM_CACHE_SIZE_MB", "8192")
    )
    original_make_model = benchmark.make_model
    original_run_model = benchmark.run_model

    def synchronize_gpu():
        cupy.cuda.get_current_stream().synchronize()
        torch.cuda.synchronize()

    def make_gpu_model(model_args, model_name, seed):
        if model_name == "svm":
            return benchmark.Pipeline(
                [
                    ("scale", benchmark.StandardScaler()),
                    (
                        "svm",
                        CuMLSVC(
                            class_weight="balanced",
                            cache_size=svm_cache_size_mb,
                            output_type="numpy",
                        ),
                    ),
                ]
            )
        if model_name == "mlp":
            return benchmark.Pipeline(
                [
                    ("scale", benchmark.StandardScaler()),
                    (
                        "mlp",
                        TorchMLPClassifier(
                            max_iter=model_args.mlp_max_iter,
                            early_stopping=model_args.mlp_early_stopping,
                            validation_fraction=(
                                model_args.mlp_validation_fraction
                            ),
                            random_state=seed,
                        ),
                    ),
                ]
            )
        if model_name == "random_forest":
            return benchmark.RandomForestClassifier(
                class_weight="balanced",
                # Keep GridSearchCV serial and parallelize tree construction.
                # This avoids loky worker startup after CUDA initialization.
                n_jobs=rf_n_jobs,
                random_state=seed,
            )
        return original_make_model(model_args, model_name, seed)

    def run_model_with_backend(model_name, model_args, *run_args, **run_kwargs):
        requested_n_jobs = model_args.n_jobs
        model_args.n_jobs = 1
        try:
            return original_run_model(
                model_name, model_args, *run_args, **run_kwargs
            )
        finally:
            model_args.n_jobs = requested_n_jobs
            gc.collect()
            if model_name == "svm":
                cupy.get_default_memory_pool().free_all_blocks()
                cupy.get_default_pinned_memory_pool().free_all_blocks()
            elif model_name == "mlp":
                torch.cuda.empty_cache()

    benchmark.make_model = make_gpu_model
    benchmark.run_model = run_model_with_backend
    benchmark.synchronize_accelerator = synchronize_gpu
    benchmark.parse_args = lambda: args

    print("SVM backend: cuml.svm.SVC", flush=True)
    print("RF backend: scikit-learn CPU", flush=True)
    print("MLP backend: PyTorch CUDA", flush=True)
    print(f"cuML version: {cuml.__version__}", flush=True)
    print(f"CUDA_VISIBLE_DEVICES: {visible_devices}", flush=True)
    print(f"GPU SVC cache size: {svm_cache_size_mb:g} MiB", flush=True)
    print("CPU GridSearchCV jobs for RF: 1", flush=True)
    print(f"CPU threads per RF fit: {rf_n_jobs}", flush=True)
    benchmark.main()


if __name__ == "__main__":
    main()
