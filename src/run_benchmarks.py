#!/usr/bin/env python
"""Run frozen benchmarks with portable input and output roots."""

import argparse
import json
import os
from pathlib import Path
import pickle
import shlex
import subprocess
import sys
import tempfile

from fusion_embeddings import FUSIONS, canonical_embeddings, ensure_embedding

ROOT = Path(__file__).resolve().parents[1]
SCOPES = ("intersect", "all_genes")
TASKS = {
    "single_gene": ("go", "omim", "go_temporal"),
    "gene_pair": ("ng", "sl", "tf", "pombe_ng"),
    "gene_set": ("kegg_go", "bto_doid", "go_temporal"),
}
SINGLE_SPLITS = {
    "go": "go_folds_splits/go_gene_level_splits_v2.pkl",
    "omim": "omim_folds_splits/omim_gene_level_splits_v2.pkl",
    "go_temporal": "go_generalization_folds_splits/go_generalization_gene_level_splits_v2.pkl",
}
GENE_SETS = {
    "kegg_go": (
        "KEGG_CPDB.gmt",
        "hsa_EXP_ALL_BP_propagated.gmt",
        "matched_pair_kegg_go.txt",
    ),
    "bto_doid": (
        "bto_specific.gmt",
        "omim.20231030.prop.gmt",
        "matched_list_bto_doid.txt",
    ),
    "go_temporal": (
        "2026-08-05_hsa_EXP_ALL_BP_propagated.gmt",
        "hsa_EXP_ALL_BP_direct.gmt",
        "matched_pairs_go_go.txt",
    ),
}


def parse_args(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--benchmark", "--family", required=True, choices=TASKS)
    parser.add_argument("--task", default="all", help="Family task name or all")
    parser.add_argument(
        "--scope",
        choices=(*SCOPES, "both"),
        default=None,
        help="Default: intersect; array indices select their own scope",
    )
    selection = parser.add_mutually_exclusive_group(required=True)
    selection.add_argument(
        "--embedding",
        "--embeddings",
        nargs="+",
        help="Canonical embedding names, or all",
    )
    selection.add_argument(
        "--array-index", type=int, help="0..95: 2 * embedding index + scope index"
    )
    parser.add_argument(
        "--models",
        nargs="+",
        choices=("svm", "random_forest", "mlp"),
        default=["svm", "random_forest", "mlp"],
    )
    parser.add_argument(
        "--operations",
        "--operation",
        nargs="+",
        choices=("concat", "product", "sum"),
        default=["concat", "product", "sum"],
    )
    parser.add_argument(
        "--backend",
        choices=("cpu", "gpu"),
        default="cpu",
        help="Single-gene GPU accelerates SVM only; pair GPU accelerates SVM/MLP",
    )
    parser.add_argument("--n-jobs", type=int, default=8)
    parser.add_argument(
        "--n-bootstrap",
        type=int,
        default=None,
        help="Default: 1000; single_gene uses 0 (CIs computed across terms downstream)",
    )
    parser.add_argument(
        "--n-iterations", type=int, default=1000, help="ANDES iterations"
    )
    parser.add_argument(
        "--data-root",
        type=Path,
        default=Path(os.environ.get("BENCHMARK_DATA_ROOT", ROOT / "data")),
    )
    parser.add_argument(
        "--embedding-root",
        "--embeddings-root",
        type=Path,
        default=os.environ.get("BENCHMARK_EMBEDDING_ROOT"),
        help="Default: DATA_ROOT/embeddings",
    )
    parser.add_argument(
        "--out-root",
        type=Path,
        default=Path(os.environ.get("BENCHMARK_OUT_ROOT", ROOT / "results/raw")),
    )
    parser.add_argument(
        "--andes-root",
        type=Path,
        default=os.environ.get("ANDES_ROOT"),
        help="Default: DATA_ROOT/ANDES",
    )
    parser.add_argument(
        "--holdout-genes",
        type=Path,
        help="Opt-in single-gene holdout restriction; no default",
    )
    parser.add_argument(
        "--skip-completed", action=argparse.BooleanOptionalAction, default=True
    )
    parser.add_argument(
        "--dry-run",
        action="store_true",
        help="Print commands without input checks, fusion writes, or execution",
    )
    args = parser.parse_args(argv)
    if args.task != "all" and args.task not in TASKS[args.benchmark]:
        parser.error(
            "--task for {} must be one of: all, {}".format(
                args.benchmark, ", ".join(TASKS[args.benchmark])
            )
        )
    if (
        args.n_jobs < 1
        or args.n_iterations < 1
        or (args.n_bootstrap is not None and args.n_bootstrap < 0)
    ):
        parser.error(
            "--n-jobs/--n-iterations must be positive and --n-bootstrap nonnegative"
        )
    if args.holdout_genes and args.benchmark != "single_gene":
        parser.error("--holdout-genes is only supported for single_gene")
    if args.benchmark == "gene_set" and args.backend != "cpu":
        parser.error("gene_set uses the CPU backend")
    if args.array_index is not None and args.scope is not None:
        parser.error("--array-index already selects a scope; omit --scope")
    args.data_root = args.data_root.resolve()
    args.embedding_root = (
        args.embedding_root or args.data_root / "embeddings"
    ).resolve()
    args.andes_root = (args.andes_root or args.data_root / "ANDES").resolve()
    args.out_root = args.out_root.resolve()
    if args.holdout_genes:
        args.holdout_genes = args.holdout_genes.resolve()
    args.models = list(dict.fromkeys(args.models))
    args.operations = list(dict.fromkeys(args.operations))
    if args.n_bootstrap is None:
        args.n_bootstrap = 0 if args.benchmark == "single_gene" else 1000
    return args


def selections(args):
    names = canonical_embeddings(args.data_root / "embed_meta.csv")
    if args.array_index is not None:
        if not 0 <= args.array_index < len(names) * len(SCOPES):
            raise ValueError(
                "--array-index must be between 0 and {}".format(len(names) * 2 - 1)
            )
        return [(names[args.array_index // 2], SCOPES[args.array_index % 2])]
    requested = (
        names if args.embedding == ["all"] else list(dict.fromkeys(args.embedding))
    )
    unknown = [name for name in requested if name not in names]
    if unknown:
        raise ValueError("Unknown embedding(s): {}".format(", ".join(unknown)))
    scopes = SCOPES if args.scope == "both" else (args.scope or "intersect",)
    return [(name, scope) for name in requested for scope in scopes]


def split_path(args, task):
    if args.benchmark == "single_gene":
        return args.data_root / "data_splits/gene_level_benchmark" / SINGLE_SPLITS[task]
    task = "pombe" if task == "pombe_ng" else task
    return (
        args.data_root
        / "data_splits/gene_pair_benchmark"
        / (task + "_homology_t30_nested_cv_splits.pkl")
    )


def preflight(args, selected, tasks):
    required = []
    if args.benchmark == "gene_set":
        required.append(args.andes_root / "src/set_analysis_func.py")
        for task in tasks:
            first, second, matched = GENE_SETS[task]
            required.extend(
                (
                    args.data_root / "gmt" / first,
                    args.data_root / "gmt" / second,
                    args.data_root / "matched_pairs" / matched,
                )
            )
    else:
        required.extend(split_path(args, task) for task in tasks)
    if args.holdout_genes:
        required.append(args.holdout_genes)
    problems = [str(path) for path in required if not path.is_file()]
    for name, scope in selected:
        directory = args.embedding_root / scope / name
        csvs = list(directory.glob("*.csv"))
        txts = list(directory.glob("*.txt"))
        complete = len(csvs) == len(txts) == 1 and all(
            path.stat().st_size for path in csvs + txts
        )
        if name in FUSIONS and not complete:
            components = FUSIONS[name][0]
        else:
            components = (name,)
        for component in components:
            directory = args.embedding_root / scope / component
            csvs = list(directory.glob("*.csv"))
            txts = list(directory.glob("*.txt"))
            if (
                len(csvs) != 1
                or len(txts) != 1
                or not all(path.stat().st_size for path in csvs + txts)
            ):
                problems.append(
                    "{} (need one nonempty embedding CSV and one gene-list TXT)".format(
                        directory
                    )
                )
    if problems:
        raise FileNotFoundError(
            "Missing or incomplete inputs:\n{}\nObtain the missing methods and place each CSV/TXT pair under "
            "EMBEDDING_ROOT/{{intersect,all_genes}}/NAME, or use --embedding-root "
            "(BENCHMARK_EMBEDDING_ROOT). The original Zenodo release does not contain all 42 methods.".format(
                "\n".join(dict.fromkeys(problems))
            )
        )


def load_result(path):
    if not path.is_file() or path.stat().st_size == 0:
        return None
    try:
        with path.open("rb") as handle:
            result = pickle.load(handle)
    except (EOFError, pickle.UnpicklingError):
        return None
    return result if isinstance(result, dict) else None


def rich_single(result, model, holdout_genes):
    schema = (
        "gene_level_multilabel_mlp_results_v2"
        if model == "mlp"
        else "gene_level_single_task_benchmark_v3"
    )
    if not result or result.get("schema_version") != schema:
        return False
    if result.get("settings", {}).get("holdout_genes") != (
        str(holdout_genes) if holdout_genes else None
    ):
        return False
    if model == "mlp":
        return all(
            key in result
            for key in (
                "cv_fold_results",
                "holdout_term_results",
                "holdout_predictions",
            )
        )
    payload = result.get("models", {}).get(model, {})
    return all(
        key in payload
        for key in ("fold_results", "holdout_results", "holdout_predictions")
    )


def rich_pair_models(result):
    if not result or result.get("schema_version") != "gene_pair_benchmark_results_v3":
        return []
    if not all(
        key in result
        for key in (
            "fold_results",
            "summary",
            "stratified_results",
            "stratified_summary",
        )
    ):
        return []
    return [
        model
        for model, payload in result.get("model_payloads", {}).items()
        if all(
            key in payload
            for key in ("rows", "outer_predictions", "outer_pr_curves", "bootstrap_ci")
        )
    ]


def input_settings(args, task, scope, name):
    directory = args.embedding_root / scope / name
    paths = [
        split_path(args, task),
        *sorted(directory.glob("*.csv")),
        *sorted(directory.glob("*.txt")),
    ]
    if args.holdout_genes:
        paths.append(args.holdout_genes)
    return {
        "task": task,
        "scope": scope,
        "embedding": name,
        "files": [
            (str(path.resolve()), path.stat().st_size, path.stat().st_mtime_ns)
            for path in paths
        ],
    }


def model_backend(args, model):
    return (
        args.backend
        if model == "svm" or (args.benchmark == "gene_pair" and model == "mlp")
        else "cpu"
    )


def settings_match(result, args, inputs, models):
    expected = {"n_bootstrap": args.n_bootstrap, "random_state": 42, "pr_k": 10}
    return (
        all(
            result.get("settings", {}).get(key) == value
            for key, value in expected.items()
        )
        and result.get("runner_inputs") == inputs
        and all(
            result.get("runner_backends", {}).get(model) == model_backend(args, model)
            for model in models
        )
    )


def save_pickle_atomic(result, path):
    temporary = path.with_suffix(".pkl.tmp")
    with temporary.open("wb") as handle:
        pickle.dump(result, handle)
    temporary.replace(path)


def execute(command, args):
    print(shlex.join([str(part) for part in command]), flush=True)
    if not args.dry_run:
        environment = os.environ.copy()
        threads = (
            1
            if args.benchmark == "gene_pair" and args.backend == "cpu"
            else args.n_jobs
        )
        for key in (
            "OMP_NUM_THREADS",
            "OPENBLAS_NUM_THREADS",
            "MKL_NUM_THREADS",
            "NUMEXPR_NUM_THREADS",
        ):
            environment[key] = str(threads)
        subprocess.run(
            [str(part) for part in command], cwd=ROOT, env=environment, check=True
        )


def single_gene(args, task, scope, name, directory):
    inputs = None if args.dry_run else input_settings(args, task, scope, name)
    for model in args.models:
        output = (
            args.out_root
            / "single_gene"
            / task
            / scope
            / name
            / ("multilabel_mlp" if model == "mlp" else model)
        )
        filename = name + (
            "_multilabel_mlp_results.pkl"
            if model == "mlp"
            else "_gene_level_results.pkl"
        )
        previous = load_result(output / filename)
        if args.skip_completed and rich_single(previous, model, args.holdout_genes):
            if not args.dry_run and not settings_match(previous, args, inputs, [model]):
                raise ValueError(
                    "Existing result settings/inputs differ or lack a fingerprint: {}; use --no-skip-completed or a separate --out-root".format(
                        output / filename
                    )
                )
            print("Skipping complete result: {}".format(output / filename), flush=True)
            continue
        script = (
            "gene_level_multilabel_mlp.py"
            if model == "mlp"
            else (
                "gene_level_benchmarks_gpu.py"
                if args.backend == "gpu" and model == "svm"
                else "gene_level_benchmarks.py"
            )
        )
        command = [
            sys.executable,
            ROOT / "src/gene_level_benchmark" / script,
            "--subfolder",
            directory,
            "--splits-pkl",
            split_path(args, task),
            "--out-root",
            output,
            "--n-bootstrap",
            args.n_bootstrap,
        ]
        if model != "mlp":
            command.extend(("--models", model, "--n-jobs", args.n_jobs))
        if args.holdout_genes:
            command.extend(("--holdout-genes", args.holdout_genes))
        execute(command, args)
        if not args.dry_run:
            result = load_result(output / filename)
            if not rich_single(result, model, args.holdout_genes):
                raise RuntimeError(
                    "Core did not produce the expected rich result: {}".format(
                        output / filename
                    )
                )
            result["runner_inputs"] = inputs
            result["runner_backends"] = {model: model_backend(args, model)}
            save_pickle_atomic(result, output / filename)


def merge_pair_results(previous, current):
    import pandas as pd

    sys.path.insert(0, str(ROOT / "src/gene_pair_benchmark"))
    from gene_pair_benchmarks import paired_wilcoxon_comparisons

    replaced = set(current["models"])
    merged = dict(current)
    merged["model_payloads"] = {
        **previous["model_payloads"],
        **current["model_payloads"],
    }
    merged["models"] = list(merged["model_payloads"])
    for key in ("fold_results", "summary", "stratified_results", "stratified_summary"):
        old = previous[key]
        if not old.empty:
            old = old.loc[~old["model"].isin(replaced)]
        merged[key] = pd.concat([old, current[key]], ignore_index=True)
    merged["wilcoxon"] = paired_wilcoxon_comparisons(
        merged["fold_results"],
        metrics=("outer_AUC", "outer_AUPRC", "outer_AUPRC_adjusted", "outer_PR@10"),
    )
    return merged


def save_pair_results(result, directory, name, operation):
    stem = name + "_" + operation
    result["summary"].to_csv(directory / (stem + ".csv"), index=False)
    result["wilcoxon"].to_csv(directory / (stem + "_wilcoxon.csv"), index=False)
    result["inner_split_diagnostics"].to_csv(
        directory / (stem + "_inner_split_diagnostics.csv"), index=False
    )
    for stratification in ("study", "ortholog_homology", "training_homology"):
        for key, suffix in (
            ("stratified_results", "_stratified.csv"),
            ("stratified_summary", "_stratified_summary.csv"),
        ):
            frame = result[key]
            if not frame.empty:
                subset = frame.loc[frame["stratification"] == stratification]
                if not subset.empty:
                    subset.to_csv(
                        directory / (stem + "_" + stratification + suffix), index=False
                    )
    path = directory / (stem + "_results.pkl")
    save_pickle_atomic(result, path)


def gene_pair(args, task, scope, name, directory):
    inputs = None if args.dry_run else input_settings(args, task, scope, name)
    for operation in args.operations:
        output = args.out_root / "gene_pair" / task / scope / name / operation
        filename = name + "_" + operation + "_results.pkl"
        previous = load_result(output / filename)
        completed = rich_pair_models(previous)
        if (
            completed
            and not args.dry_run
            and not settings_match(
                previous, args, inputs, set(completed).intersection(args.models)
            )
        ):
            if not args.skip_completed and set(completed).issubset(args.models):
                previous, completed = None, []
            else:
                raise ValueError(
                    "Existing pair settings/inputs differ or lack a fingerprint: {}; use a separate --out-root or --no-skip-completed with every existing model".format(
                        output / filename
                    )
                )
        models = [
            model
            for model in args.models
            if not args.skip_completed or model not in completed
        ]
        if not models:
            print("Skipping complete result: {}".format(output / filename), flush=True)
            continue
        script = (
            "gene_pair_benchmarks_gpu.py"
            if args.backend == "gpu"
            else "gene_pair_benchmarks.py"
        )
        command = [
            sys.executable,
            ROOT / "src/gene_pair_benchmark" / script,
            "--subfolder",
            directory,
            "--cv-pkl",
            split_path(args, task),
            "--operation",
            operation,
            "--suffix",
            operation,
            "--models",
            *models,
            "--n-jobs",
            args.n_jobs,
            "--n-bootstrap",
            args.n_bootstrap,
        ]
        if args.dry_run:
            execute(command + ["--out-root", output], args)
            continue
        output.mkdir(parents=True, exist_ok=True)
        with tempfile.TemporaryDirectory(prefix=".pending-", dir=output) as temporary:
            execute(command + ["--out-root", temporary], args)
            current = load_result(Path(temporary) / filename)
            if not current or not set(models).issubset(rich_pair_models(current)):
                raise RuntimeError(
                    "Core did not produce the expected rich result: {}".format(filename)
                )
            if completed:
                current = merge_pair_results(previous, current)
            current["runner_inputs"] = inputs
            current["runner_backends"] = {
                **(previous.get("runner_backends", {}) if completed else {}),
                **{model: model_backend(args, model) for model in models},
            }
            save_pair_results(current, output, name, operation)


def gene_set_complete(output, scope, task, name, args):
    complete = True
    for method in ("ANDES", "cos_sim"):
        for mode in ("overlap", "no_overlap"):
            directory = output / method / mode / scope / task / name
            suffixes = [
                "scores.csv",
                "matched_pair_ranks.csv",
                "term_auroc.csv",
                "summary.csv",
                "term_diagnostics.csv",
                "metadata.json",
            ]
            if method == "ANDES":
                suffixes.append("raw_scores.csv")
            if not all(
                (directory / (name + "_" + suffix)).is_file()
                and (directory / (name + "_" + suffix)).stat().st_size > 0
                for suffix in suffixes
            ):
                complete = False
                continue
            try:
                with (directory / (name + "_metadata.json")).open() as handle:
                    metadata = json.load(handle)
            except (ValueError, OSError):
                raise ValueError(
                    "Invalid gene-set metadata in {}; use --no-skip-completed".format(
                        directory
                    )
                )
            if metadata.get("schema_version") != "gene_set_matched_ranking_v2":
                raise ValueError(
                    "Existing gene-set metadata schema differs; use --no-skip-completed or a separate --out-root"
                )
            first, second, matched = GENE_SETS[task]
            expected = {
                "embedding": name,
                "embedding_scope": scope,
                "dataset": task,
                "geneset1": str(args.data_root / "gmt" / first),
                "geneset2": str(args.data_root / "gmt" / second),
                "matched_pairs": str(args.data_root / "matched_pairs" / matched),
                "embedding_csv": str(
                    next((args.embedding_root / scope / name).glob("*.csv"))
                ),
                "gene_list_txt": str(
                    next((args.embedding_root / scope / name).glob("*.txt"))
                ),
                "random_state": 42,
                "min_set_size": 10,
                "max_set_size": 100000 if task == "go_temporal" else 300,
                "temporal_new_only_cohort_created": task == "go_temporal",
                "n_iterations": args.n_iterations if method == "ANDES" else None,
            }
            if any(metadata.get(key) != value for key, value in expected.items()):
                raise ValueError(
                    "Existing gene-set settings/inputs differ in {}; use --no-skip-completed or a separate --out-root".format(
                        directory
                    )
                )
    return complete


def gene_set(args, task, scope, name, directory):
    output = args.out_root / "gene_set"
    if (
        not args.dry_run
        and args.skip_completed
        and gene_set_complete(output, scope, task, name, args)
    ):
        print(
            "Skipping complete gene-set bundles: {} {} {}".format(task, scope, name),
            flush=True,
        )
        return
    first, second, matched = GENE_SETS[task]
    command = [
        sys.executable,
        ROOT / "src/gene_set_benchmark/gene_set_benchmarks.py",
        "--embedding-dir",
        directory,
        "--embedding-scope",
        scope,
        "--dataset-name",
        task,
        "--geneset1",
        args.data_root / "gmt" / first,
        "--geneset2",
        args.data_root / "gmt" / second,
        "--matched-pairs",
        args.data_root / "matched_pairs" / matched,
        "--andes-root",
        args.andes_root,
        "--out-root",
        output,
        "--n-jobs",
        args.n_jobs,
        "--n-iterations",
        args.n_iterations,
        "--max-set-size",
        100000 if task == "go_temporal" else 300,
    ]
    if task == "go_temporal":
        command.append("--make-temporal-new-only-cohort")
    if args.skip_completed:
        command.append("--skip-completed")
    execute(command, args)


def main(argv=None):
    args = parse_args(argv)
    selected = selections(args)
    tasks = TASKS[args.benchmark] if args.task == "all" else (args.task,)
    if not args.dry_run:
        preflight(args, selected, tasks)
    for name, scope in selected:
        print("{} | {} | {}".format(args.benchmark, scope, name), flush=True)
        directory = args.embedding_root / scope / name
        if not args.dry_run:
            directory = ensure_embedding(args.embedding_root, scope, name)
        elif name in FUSIONS:
            print("Reuse/build fusion if needed: {}".format(directory), flush=True)
        for task in tasks:
            {"single_gene": single_gene, "gene_pair": gene_pair, "gene_set": gene_set}[
                args.benchmark
            ](args, task, scope, name, directory)


if __name__ == "__main__":
    try:
        main()
    except (ValueError, FileNotFoundError) as error:
        sys.exit(str(error))
