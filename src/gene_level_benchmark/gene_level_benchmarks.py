#!/usr/bin/env python
import os

import argparse
import itertools
import time

import numpy as np
import pandas as pd
from sklearn.ensemble import RandomForestClassifier
from sklearn.pipeline import Pipeline
from sklearn.preprocessing import StandardScaler
from sklearn.svm import SVC

from gene_level_common import (
    add_ci_columns,
    bootstrap_ci,
    filter_terms_by_fold_class_count,
    get_xy,
    load_embedding,
    load_gene_level_splits,
    make_pr_curve,
    nanmean,
    paired_wilcoxon_comparisons,
    params_to_key,
    parse_float_list,
    parse_int_list,
    parse_rf_max_features,
    safe_binary_metrics,
    save_pickle,
    select_best_record,
    stable_seed,
    evaluate_study_stratified_predictions,
)

DEFAULT_C_VALUES = "0.1,1.0,10.0,100.0,1000.0"
METRICS = ("AUC", "AUPRC", "AUPRC_adjusted", "PR@10")


def parse_args():
    parser = argparse.ArgumentParser(
        description="Single-task gene-level SVM/random-forest benchmark"
    )
    parser.add_argument(
        "--subfolder",
        required=True,
        help="Path to embedding subfolder containing CSV and gene-list .txt",
    )
    parser.add_argument(
        "--splits-pkl",
        help="Path to future gene_level_v2 split pickle. If omitted, legacy fold pickles are used.",
    )
    parser.add_argument("--cv-fold1-pkl", help="Legacy task_cv_fold1_dict_all.pkl")
    parser.add_argument("--cv-fold2-pkl", help="Legacy task_cv_fold2_dict_all.pkl")
    parser.add_argument("--cv-fold3-pkl", help="Legacy task_cv_fold3_dict_all.pkl")
    parser.add_argument("--holdout-pkl", help="Legacy task_holdout_dict.pkl")
    parser.add_argument(
        "--holdout-genes",
        help="Optional gene-list TXT restricting holdout evaluation only",
    )
    parser.add_argument(
        "-d", "--out-root", required=True, help="Output directory to save results"
    )
    parser.add_argument(
        "--models",
        nargs="+",
        choices=["svm", "random_forest"],
        default=["svm", "random_forest"],
        help="Models to run",
    )
    parser.add_argument("--svm-c-values", default=DEFAULT_C_VALUES)
    parser.add_argument("--rf-n-estimators", default="300")
    parser.add_argument("--rf-max-features", default="sqrt")
    parser.add_argument("--rf-min-samples-leaf", default="1,5")
    parser.add_argument("--n-jobs", type=int, default=3)
    parser.add_argument("--n-bootstrap", type=int, default=1000)
    parser.add_argument("--random-state", type=int, default=42)
    parser.add_argument("--pr-k", type=int, default=10)
    parser.add_argument(
        "--min-class-count-per-fold",
        type=int,
        default=3,
        help=(
            "Remove a term after embedding filtering if any CV fold or holdout has fewer "
            "than this many positives or negatives (default: 3)"
        ),
    )
    return parser.parse_args()


def build_param_grid(args, model_name):
    if model_name == "svm":
        return [{"C": value} for value in parse_float_list(args.svm_c_values)]

    if model_name == "random_forest":
        return [
            {
                "n_estimators": n_estimators,
                "max_features": max_features,
                "min_samples_leaf": min_samples_leaf,
            }
            for n_estimators, max_features, min_samples_leaf in itertools.product(
                parse_int_list(args.rf_n_estimators),
                parse_rf_max_features(args.rf_max_features),
                parse_int_list(args.rf_min_samples_leaf),
            )
        ]

    raise ValueError(f"Unsupported model: {model_name}")


def make_model(model_name, params, args, seed):
    if model_name == "svm":
        return Pipeline(
            [
                ("scale", StandardScaler()),
                (
                    "svm",
                    SVC(
                        C=params["C"],
                        class_weight="balanced",
                    ),
                ),
            ]
        )

    if model_name == "random_forest":
        return RandomForestClassifier(
            n_estimators=params["n_estimators"],
            max_features=params["max_features"],
            min_samples_leaf=params["min_samples_leaf"],
            class_weight="balanced",
            n_jobs=args.n_jobs,
            random_state=seed,
        )

    raise ValueError(f"Unsupported model: {model_name}")


def binary_model_scores(model, X):
    if hasattr(model, "decision_function"):
        return model.decision_function(X)

    probabilities = model.predict_proba(X)
    classes = list(model.classes_)
    if 1 not in classes:
        return np.full(X.shape[0], np.nan)
    return probabilities[:, classes.index(1)]


def build_term_fold_data(term_splits, embedding_df):
    fold_data = []
    cv_split_names = ("fold1", "fold2", "fold3")
    for test_split in cv_split_names:
        train_splits = [name for name in cv_split_names if name != test_split]
        train_df = pd.concat(
            [term_splits[name] for name in train_splits], ignore_index=True
        )
        test_df = term_splits[test_split]
        X_train, y_train, train_genes = get_xy(
            train_df, embedding_df, return_genes=True
        )
        X_test, y_test, test_genes = get_xy(test_df, embedding_df, return_genes=True)
        fold_data.append(
            {
                "fold": test_split,
                "X_train": X_train,
                "y_train": y_train,
                "train_genes": train_genes,
                "X_test": X_test,
                "y_test": y_test,
                "test_genes": test_genes,
            }
        )
    return fold_data


def empty_prediction_frame(genes, y_true):
    return pd.DataFrame({"gene": genes, "y_true": y_true, "y_score": np.nan})


def evaluate_param_grid_entry(model_name, params, fold_data, term, args):
    fold_records = []
    fold_pr_curves = {}
    fold_predictions = {}
    param_key = params_to_key(params)

    for fold in fold_data:
        start_time = time.time()
        y_train = fold["y_train"]
        y_test = fold["y_test"]

        base_record = {
            "task_term": term,
            "model": model_name,
            "params": param_key,
            "fold": fold["fold"],
            "n_train": int(y_train.size),
            "n_test": int(y_test.size),
            "n_train_pos": int(np.sum(y_train == 1)),
            "n_train_neg": int(np.sum(y_train == 0)),
        }

        if y_train.size == 0 or y_test.size == 0 or np.unique(y_train).size < 2:
            eval_start = time.time()
            scores = np.full(y_test.size, np.nan)
            metrics = safe_binary_metrics(y_test, scores, k=args.pr_k)
            pr_curve = make_pr_curve([], [])
            eval_time = time.time() - eval_start
            record = {
                **base_record,
                **metrics,
                "fold_eval_time": eval_time,
                "fold_time": time.time() - start_time,
                "status": "skipped",
            }
            fold_records.append(record)
            fold_pr_curves[fold["fold"]] = pr_curve
            fold_predictions[fold["fold"]] = empty_prediction_frame(
                fold["test_genes"], y_test
            )
            continue

        seed = stable_seed(args.random_state, model_name, term, param_key, fold["fold"])
        model = make_model(model_name, params, args, seed)
        model.fit(fold["X_train"], y_train)
        eval_start = time.time()
        scores = binary_model_scores(model, fold["X_test"])
        metrics = safe_binary_metrics(y_test, scores, k=args.pr_k)
        pr_curve = make_pr_curve(y_test, scores)
        eval_time = time.time() - eval_start
        record = {
            **base_record,
            **metrics,
            "fold_eval_time": eval_time,
            "fold_time": time.time() - start_time,
            "status": "ok",
        }
        fold_records.append(record)
        fold_pr_curves[fold["fold"]] = pr_curve
        fold_predictions[fold["fold"]] = pd.DataFrame(
            {"gene": fold["test_genes"], "y_true": y_test, "y_score": scores}
        )

    aggregate = {
        "task_term": term,
        "model": model_name,
        "params": param_key,
        **params,
        "AUC": nanmean([record["AUC"] for record in fold_records]),
        "AUPRC": nanmean([record["AUPRC"] for record in fold_records]),
        "AUPRC_baseline": nanmean(
            [record["AUPRC_baseline"] for record in fold_records]
        ),
        "AUPRC_adjusted": nanmean(
            [record["AUPRC_adjusted"] for record in fold_records]
        ),
        "PR@10": nanmean([record["PR@10"] for record in fold_records]),
        "avg_fold_eval_time": nanmean(
            [record["fold_eval_time"] for record in fold_records]
        ),
        "avg_fold_time": nanmean([record["fold_time"] for record in fold_records]),
        "n_valid_folds": int(sum(record["status"] == "ok" for record in fold_records)),
    }
    return aggregate, fold_records, fold_pr_curves, fold_predictions


def train_and_evaluate_holdout(
    model_name, params, term_splits, embedding_df, term, args
):
    train_df = pd.concat(
        [term_splits["fold1"], term_splits["fold2"], term_splits["fold3"]],
        ignore_index=True,
    )
    holdout_df = term_splits["holdout"]
    X_train, y_train, train_genes = get_xy(train_df, embedding_df, return_genes=True)
    X_holdout, y_holdout, holdout_genes = get_xy(
        holdout_df, embedding_df, return_genes=True
    )

    unique_train_before = int(train_df["gene"].nunique())
    unique_train_after = int(len(set(train_genes)))

    start_time = time.time()
    if y_train.size == 0 or y_holdout.size == 0 or np.unique(y_train).size < 2:
        eval_start = time.time()
        scores = np.full(y_holdout.size, np.nan)
        metrics = safe_binary_metrics(y_holdout, scores, k=args.pr_k)
        pr_curve = make_pr_curve(y_holdout, scores)
        holdout_eval_time = time.time() - eval_start
        status = "skipped"
    else:
        seed = stable_seed(
            args.random_state, model_name, term, params_to_key(params), "holdout"
        )
        model = make_model(model_name, params, args, seed)
        model.fit(X_train, y_train)
        eval_start = time.time()
        scores = binary_model_scores(model, X_holdout)
        metrics = safe_binary_metrics(y_holdout, scores, k=args.pr_k)
        pr_curve = make_pr_curve(y_holdout, scores)
        holdout_eval_time = time.time() - eval_start
        status = "ok"
    holdout_time = time.time() - start_time

    bootstrap_start = time.time()
    ci = bootstrap_ci(
        y_holdout,
        scores,
        n_bootstrap=args.n_bootstrap,
        random_state=stable_seed(args.random_state, model_name, term, "holdout_ci"),
        k=args.pr_k,
    )
    bootstrap_time = time.time() - bootstrap_start
    record = {
        "task_term": term,
        "model": model_name,
        "params": params_to_key(params),
        **params,
        **metrics,
        "holdout_eval_time": holdout_eval_time,
        "holdout_time": holdout_time,
        "bootstrap_time": bootstrap_time,
        "training_gene_in_emb": unique_train_after,
        "training_gene_all": unique_train_before,
        "status": status,
    }
    add_ci_columns(record, ci)

    predictions = pd.DataFrame(
        {"gene": holdout_genes, "y_true": y_holdout, "y_score": scores}
    )
    return record, pr_curve, predictions, ci


def run_single_model(model_name, split_data, embedding_df, embedding_meta, args):
    param_grid = build_param_grid(args, model_name)
    model_results = {
        "fold_results": {},
        "holdout_results": {},
        "cv_param_results": {},
        "cv_fold_details": {},
        "cv_pr_curves": {},
        "cv_predictions": {},
        "holdout_pr_curves": {},
        "holdout_predictions": {},
        "bootstrap_ci": {},
    }
    fold_summary_rows = []
    holdout_summary_rows = []

    for term in split_data["terms"]:
        print(f"{model_name}:{term}", flush=True)
        term_splits = split_data["term_splits"][term]
        fold_data = build_term_fold_data(term_splits, embedding_df)

        param_records = []
        param_payloads = {}
        for params in param_grid:
            aggregate, fold_records, fold_curves, fold_predictions = (
                evaluate_param_grid_entry(model_name, params, fold_data, term, args)
            )
            param_records.append(aggregate)
            param_payloads[aggregate["params"]] = {
                "fold_records": fold_records,
                "fold_pr_curves": fold_curves,
                "fold_predictions": fold_predictions,
                "params": params,
            }

        best_record = select_best_record(param_records)
        if best_record is None:
            continue

        best_payload = param_payloads[best_record["params"]]
        best_params = best_payload["params"]

        fold_record = {
            "subfolder": embedding_meta["subfolder"],
            "task_term": term,
            "model": model_name,
            "params": best_record["params"],
            **best_params,
            "AUC": best_record["AUC"],
            "AUPRC": best_record["AUPRC"],
            "AUPRC_baseline": best_record["AUPRC_baseline"],
            "AUPRC_adjusted": best_record["AUPRC_adjusted"],
            "PR@10": best_record["PR@10"],
            "avg_fold_eval_time": best_record["avg_fold_eval_time"],
            "avg_fold_time": best_record["avg_fold_time"],
            "n_valid_folds": best_record["n_valid_folds"],
        }
        fold_summary_rows.append(fold_record)
        model_results["fold_results"][term] = pd.DataFrame([fold_record]).set_index(
            "subfolder"
        )
        model_results["cv_param_results"][term] = pd.DataFrame(param_records)
        model_results["cv_fold_details"][term] = pd.DataFrame(
            best_payload["fold_records"]
        )
        model_results["cv_pr_curves"][term] = best_payload["fold_pr_curves"]
        model_results["cv_predictions"][term] = best_payload["fold_predictions"]

        holdout_record, pr_curve, predictions, ci = train_and_evaluate_holdout(
            model_name, best_params, term_splits, embedding_df, term, args
        )
        holdout_record["subfolder"] = embedding_meta["subfolder"]
        holdout_summary_rows.append(holdout_record)
        model_results["holdout_results"][term] = pd.DataFrame(
            [holdout_record]
        ).set_index("subfolder")
        model_results["holdout_pr_curves"][term] = pr_curve
        model_results["holdout_predictions"][term] = predictions
        model_results["bootstrap_ci"][term] = ci

        print(
            f"  best={best_record['params']} holdout "
            f"AUC={holdout_record['AUC']:.4f} "
            f"AUPRC={holdout_record['AUPRC']:.4f} "
            f"PR@10={holdout_record['PR@10']:.4f}",
            flush=True,
        )

    model_results["fold_summary"] = pd.DataFrame(fold_summary_rows)
    model_results["holdout_summary"] = pd.DataFrame(holdout_summary_rows)
    return model_results


def write_summary_csvs(results, out_root, base):
    holdout_frames = []
    for model_result in results["models"].values():
        summary = model_result["holdout_summary"]
        if not summary.empty:
            holdout_frames.append(summary)

    if not holdout_frames:
        return []

    holdout_summary = pd.concat(holdout_frames, ignore_index=True)
    term_columns = [
        "model",
        "task_term",
        "params",
        "AUC",
        "AUC_CI_low",
        "AUC_CI_high",
        "AUPRC",
        "AUPRC_baseline",
        "AUPRC_adjusted",
        "AUPRC_adjusted_CI_low",
        "AUPRC_adjusted_CI_high",
        "AUPRC_CI_low",
        "AUPRC_CI_high",
        "PR@10",
        "PR@10_CI_low",
        "PR@10_CI_high",
        "n_eval",
        "n_pos",
        "n_neg",
        "holdout_eval_time",
        "holdout_time",
        "bootstrap_time",
        "training_gene_in_emb",
        "training_gene_all",
        "status",
    ]
    term_columns = [col for col in term_columns if col in holdout_summary.columns]
    term_out = os.path.join(out_root, f"{base}_gene_level_holdout_summary.csv")
    holdout_summary[term_columns].to_csv(term_out, index=False)

    model_summary = (
        holdout_summary.groupby("model", dropna=False)
        .agg(
            n_terms=("task_term", "nunique"),
            AUC_mean=("AUC", "mean"),
            AUPRC_mean=("AUPRC", "mean"),
            AUPRC_baseline_mean=("AUPRC_baseline", "mean"),
            AUPRC_adjusted_mean=("AUPRC_adjusted", "mean"),
            PR_at_10_mean=("PR@10", "mean"),
            AUC_median=("AUC", "median"),
            AUPRC_median=("AUPRC", "median"),
            AUPRC_adjusted_median=("AUPRC_adjusted", "median"),
            PR_at_10_median=("PR@10", "median"),
            total_holdout_eval_time=("holdout_eval_time", "sum"),
            total_holdout_time=("holdout_time", "sum"),
            total_bootstrap_time=("bootstrap_time", "sum"),
        )
        .reset_index()
    )
    model_out = os.path.join(out_root, f"{base}_gene_level_model_summary.csv")
    model_summary.to_csv(model_out, index=False)
    output_paths = [term_out, model_out]

    study_terms = results.get("study_stratified_term_results", pd.DataFrame())
    study_summary = results.get("study_stratified_summary", pd.DataFrame())
    if not study_terms.empty:
        study_terms_out = os.path.join(
            out_root, f"{base}_gene_level_study_stratified_terms.csv"
        )
        study_summary_out = os.path.join(
            out_root, f"{base}_gene_level_study_stratified_summary.csv"
        )
        study_terms.to_csv(study_terms_out, index=False)
        study_summary.to_csv(study_summary_out, index=False)
        output_paths.extend([study_terms_out, study_summary_out])
    return output_paths


def main():
    args = parse_args()
    os.makedirs(args.out_root, exist_ok=True)

    embedding_df, embedding_meta = load_embedding(args.subfolder)
    split_data = load_gene_level_splits(
        splits_pkl=args.splits_pkl,
        cv_fold1_pkl=args.cv_fold1_pkl,
        cv_fold2_pkl=args.cv_fold2_pkl,
        cv_fold3_pkl=args.cv_fold3_pkl,
        holdout_pkl=args.holdout_pkl,
        holdout_genes=args.holdout_genes,
    )
    original_terms = list(split_data["terms"])
    split_data, term_filter_diagnostics = filter_terms_by_fold_class_count(
        split_data,
        embedding_df,
        min_class_count=args.min_class_count_per_fold,
    )
    removed_terms = term_filter_diagnostics.loc[
        ~term_filter_diagnostics["keep"], "task_term"
    ].tolist()
    print(
        "Post-embedding fold/holdout filter: "
        f"kept {len(split_data['terms'])}/{len(original_terms)} terms "
        f"(minimum {args.min_class_count_per_fold} positives and negatives per split)",
        flush=True,
    )
    if removed_terms:
        print("Removed terms: " + ", ".join(map(str, removed_terms)), flush=True)
    if not split_data["terms"]:
        raise ValueError(
            "No terms remain after enforcing the post-embedding split class-count rule"
        )

    results = {
        "schema_version": "gene_level_single_task_benchmark_v3",
        "embedding": embedding_meta,
        "split_schema_version": split_data["schema_version"],
        "split_task": split_data["task"],
        "split_metadata": split_data["metadata"],
        "original_terms": original_terms,
        "terms": split_data["terms"],
        "removed_terms": removed_terms,
        "term_filter_diagnostics": term_filter_diagnostics,
        "models": {},
        "wilcoxon": None,
        "settings": {
            "models": args.models,
            "n_bootstrap": args.n_bootstrap,
            "random_state": args.random_state,
            "pr_k": args.pr_k,
            "min_class_count_per_fold": args.min_class_count_per_fold,
            "holdout_genes": args.holdout_genes,
            "AUPRC_baseline_definition": "n_pos / (n_pos + n_neg)",
            "AUPRC_adjusted_definition": ("log2(AUPRC / AUPRC_baseline)"),
        },
    }

    for model_name in args.models:
        results["models"][model_name] = run_single_model(
            model_name, split_data, embedding_df, embedding_meta, args
        )

    study_term_frames = []
    study_summary_frames = []
    for model_name, model_result in results["models"].items():
        study_terms, study_summary = evaluate_study_stratified_predictions(
            split_data,
            model_result["holdout_predictions"],
            model_name=model_name,
            n_bootstrap=args.n_bootstrap,
            random_state=args.random_state,
            k=args.pr_k,
            min_class_count=1,
        )
        model_result["study_stratified_term_results"] = study_terms
        model_result["study_stratified_summary"] = study_summary
        if not study_terms.empty:
            study_term_frames.append(study_terms)
            study_summary_frames.append(study_summary)
    results["study_stratified_term_results"] = (
        pd.concat(study_term_frames, ignore_index=True)
        if study_term_frames
        else pd.DataFrame()
    )
    results["study_stratified_summary"] = (
        pd.concat(study_summary_frames, ignore_index=True)
        if study_summary_frames
        else pd.DataFrame()
    )

    model_summaries = {}
    for model_name, model_result in results["models"].items():
        summary = model_result["holdout_summary"]
        if not summary.empty:
            model_summaries[model_name] = summary.set_index("task_term")
    results["wilcoxon"] = paired_wilcoxon_comparisons(model_summaries, metrics=METRICS)

    base = embedding_meta["name"]
    rich_out = os.path.join(args.out_root, f"{base}_gene_level_results.pkl")
    save_pickle(results, rich_out)

    for model_name, model_result in results["models"].items():
        fold_out = os.path.join(args.out_root, f"{base}_{model_name}_fold_results.pkl")
        holdout_out = os.path.join(
            args.out_root, f"{base}_{model_name}_holdout_results.pkl"
        )
        save_pickle(model_result["fold_results"], fold_out)
        save_pickle(model_result["holdout_results"], holdout_out)

    summary_csvs = write_summary_csvs(results, args.out_root, base)
    filter_out = os.path.join(
        args.out_root, f"{base}_gene_level_term_filter_diagnostics.csv"
    )
    term_filter_diagnostics.to_csv(filter_out, index=False)
    print(f"Saved rich results to {rich_out}")
    if summary_csvs:
        print("Saved summary CSVs to " + ", ".join(summary_csvs))
    print(f"Saved term-filter diagnostics to {filter_out}")


if __name__ == "__main__":
    main()
