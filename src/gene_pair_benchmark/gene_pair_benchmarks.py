#!/usr/bin/env python
import argparse
import glob
import hashlib
import json
import os
import pickle
import time

import numpy as np
import pandas as pd
from scipy.stats import wilcoxon
from sklearn.ensemble import RandomForestClassifier
from sklearn.metrics import (
    average_precision_score,
    make_scorer,
    precision_recall_curve,
    roc_auc_score,
)
from sklearn.model_selection import GridSearchCV
from sklearn.neural_network import MLPClassifier
from sklearn.pipeline import Pipeline
from sklearn.preprocessing import StandardScaler
from sklearn.svm import SVC
from sklearn.utils.class_weight import compute_sample_weight

C_VALUES = "0.1,1,10,100,1000"
N_JOBS = 3


def synchronize_accelerator():
    """Wait for asynchronous accelerator work; CPU runs require no action."""


def parse_float_list(text):
    return [float(value.strip()) for value in str(text).split(",") if value.strip()]


def parse_int_list(text):
    return [int(value.strip()) for value in str(text).split(",") if value.strip()]


def parse_rf_max_features(text):
    values = []
    for raw in str(text).split(","):
        value = raw.strip()
        if not value:
            continue
        lower = value.lower()
        if lower in {"none", "null"}:
            values.append(None)
        elif lower in {"sqrt", "log2"}:
            values.append(lower)
        elif "." in value:
            values.append(float(value))
        else:
            values.append(int(value))
    return values


def parse_hidden_layer_sizes(text):
    sizes = []
    for raw in str(text).split(";"):
        raw = raw.strip()
        if not raw:
            continue
        sizes.append(
            tuple(int(value.strip()) for value in raw.split(",") if value.strip())
        )
    return sizes


def params_to_key(params):
    return json.dumps(params, sort_keys=True, default=str)


def stable_int(*parts):
    text = "::".join(str(part) for part in parts)
    return int(hashlib.md5(text.encode("utf-8")).hexdigest()[:8], 16)


def precision_at_k(y_true, y_scores, k=10):
    y_true = np.asarray(y_true)
    y_scores = np.asarray(y_scores)
    if y_true.size == 0:
        return np.nan
    order = np.argsort(y_scores)[::-1]
    return float(np.mean(y_true[order[: min(k, y_true.size)]]))


def safe_binary_metrics(y_true, y_scores, k=10):
    y_true = np.asarray(y_true, dtype=int)
    y_scores = np.asarray(y_scores, dtype=float)
    n = int(y_true.size)
    n_pos = int(np.sum(y_true == 1))
    n_neg = int(np.sum(y_true == 0))
    n_labeled = n_pos + n_neg
    metrics = {
        "AUC": np.nan,
        "AUPRC": np.nan,
        "AUPRC_baseline": float(n_pos / n_labeled) if n_labeled > 0 else np.nan,
        "AUPRC_adjusted": np.nan,
        "PR@10": np.nan,
        "n_eval": n,
        "n_pos": n_pos,
        "n_neg": n_neg,
    }
    if y_true.size == 0 or not np.all(np.isfinite(y_scores)):
        return metrics
    if n_pos > 0 and n_neg > 0:
        metrics["AUC"] = float(roc_auc_score(y_true, y_scores))
    if n_pos > 0:
        metrics["AUPRC"] = float(average_precision_score(y_true, y_scores))
        metrics["AUPRC_adjusted"] = float(
            np.log2(metrics["AUPRC"] / metrics["AUPRC_baseline"])
        )
    metrics["PR@10"] = precision_at_k(y_true, y_scores, k=k)
    return metrics


def make_pr_curve(y_true, y_scores):
    y_true = np.asarray(y_true, dtype=int)
    y_scores = np.asarray(y_scores, dtype=float)
    if (
        y_true.size == 0
        or not np.all(np.isfinite(y_scores))
        or np.sum(y_true == 1) == 0
    ):
        return pd.DataFrame(columns=["precision", "recall", "threshold"])

    precision, recall, thresholds = precision_recall_curve(y_true, y_scores)
    threshold_values = np.append(thresholds, np.nan)
    return pd.DataFrame(
        {
            "precision": precision,
            "recall": recall,
            "threshold": threshold_values,
        }
    )


def bootstrap_ci(y_true, y_scores, n_bootstrap=1000, random_state=0, k=10):
    y_true = np.asarray(y_true, dtype=int)
    y_scores = np.asarray(y_scores, dtype=float)
    metrics = ("AUC", "AUPRC", "AUPRC_adjusted", "PR@10")
    empty = {metric: {"low": np.nan, "high": np.nan, "n": 0} for metric in metrics}
    if y_true.size == 0 or n_bootstrap <= 0 or not np.all(np.isfinite(y_scores)):
        return empty

    rng = np.random.default_rng(random_state)
    values = {metric: [] for metric in metrics}
    for _ in range(n_bootstrap):
        idx = rng.integers(0, y_true.size, size=y_true.size)
        sampled = safe_binary_metrics(y_true[idx], y_scores[idx], k=k)
        for metric in metrics:
            value = sampled[metric]
            if np.isfinite(value):
                values[metric].append(value)

    ci = {}
    for metric in metrics:
        metric_values = np.asarray(values[metric], dtype=float)
        if metric_values.size == 0:
            ci[metric] = {"low": np.nan, "high": np.nan, "n": 0}
        else:
            low, high = np.percentile(metric_values, [2.5, 97.5])
            ci[metric] = {
                "low": float(low),
                "high": float(high),
                "n": int(metric_values.size),
            }
    return ci


def add_prefixed_ci_columns(record, ci, prefix="outer_"):
    for metric, interval in ci.items():
        record[f"{prefix}{metric}_CI_low"] = interval["low"]
        record[f"{prefix}{metric}_CI_high"] = interval["high"]
        record[f"{prefix}{metric}_CI_n"] = interval["n"]


def paired_wilcoxon_comparisons(fold_df, metrics):
    rows = []
    model_names = sorted(fold_df["model"].dropna().unique())
    for i, model_a in enumerate(model_names):
        for model_b in model_names[i + 1 :]:
            left = fold_df[
                (fold_df["model"] == model_a)
                & (fold_df["fold"] != "average")
                & (fold_df["status"] == "ok")
            ].set_index("fold")
            right = fold_df[
                (fold_df["model"] == model_b)
                & (fold_df["fold"] != "average")
                & (fold_df["status"] == "ok")
            ].set_index("fold")
            common_folds = sorted(set(left.index) & set(right.index))
            for metric in metrics:
                paired = pd.DataFrame(
                    {
                        model_a: left.loc[common_folds, metric],
                        model_b: right.loc[common_folds, metric],
                    }
                ).dropna()
                statistic = np.nan
                p_value = np.nan
                if len(paired) >= 2 and np.any(
                    np.asarray(paired[model_a]) != np.asarray(paired[model_b])
                ):
                    try:
                        result = wilcoxon(paired[model_a], paired[model_b])
                        statistic = float(result.statistic)
                        p_value = float(result.pvalue)
                    except ValueError:
                        pass
                rows.append(
                    {
                        "model_a": model_a,
                        "model_b": model_b,
                        "metric": metric,
                        "n_pairs": int(len(paired)),
                        "model_a_mean": (
                            float(paired[model_a].mean()) if len(paired) else np.nan
                        ),
                        "model_b_mean": (
                            float(paired[model_b].mean()) if len(paired) else np.nan
                        ),
                        "mean_difference_a_minus_b": (
                            float((paired[model_a] - paired[model_b]).mean())
                            if len(paired)
                            else np.nan
                        ),
                        "wilcoxon_statistic": statistic,
                        "wilcoxon_pvalue": p_value,
                    }
                )
    return pd.DataFrame(rows)


def filter_pairs_labels(pairs, labels, ref_genes):
    ref_genes = set(str(gene) for gene in ref_genes)
    fp, fl, idx = [], [], []
    for i, ((g1, g2), lbl) in enumerate(zip(pairs, labels)):
        g1 = str(g1)
        g2 = str(g2)
        if g1 in ref_genes and g2 in ref_genes:
            fp.append((g1, g2))
            fl.append(int(lbl))
            idx.append(i)
    return fp, fl, idx


def class_counts(labels):
    labels = np.asarray(labels, dtype=int)
    return int(np.sum(labels == 1)), int(np.sum(labels == 0))


def prepare_cv_splits_after_filtering(
    cv_splits,
    idx_master,
    y,
    min_class_count=1,
):
    """Map nested CV indices and remove inner splits invalid after gene filtering."""
    if min_class_count < 1:
        raise ValueError("min_class_count must be at least 1")

    master_to_filtered = {
        master_idx: filtered_idx for filtered_idx, master_idx in enumerate(idx_master)
    }
    prepared = {}
    diagnostics = []

    for fold, splits in cv_splits.items():
        train_idx = [
            master_to_filtered[idx]
            for idx in splits["train_idx"]
            if idx in master_to_filtered
        ]
        outer_idx = [
            master_to_filtered[idx]
            for idx in splits["test_idx"]
            if idx in master_to_filtered
        ]
        master_to_train = {
            idx_master[filtered_idx]: train_position
            for train_position, filtered_idx in enumerate(train_idx)
        }
        y_train = y[train_idx]

        valid_inner_splits = []
        for inner_fold, (train_master, val_master) in enumerate(splits["inner_splits"]):
            inner_train_idx = [
                master_to_train[idx] for idx in train_master if idx in master_to_train
            ]
            inner_val_idx = [
                master_to_train[idx] for idx in val_master if idx in master_to_train
            ]
            train_pos, train_neg = class_counts(y_train[inner_train_idx])
            val_pos, val_neg = class_counts(y_train[inner_val_idx])

            failures = []
            if train_pos < min_class_count:
                failures.append("train_pos")
            if train_neg < min_class_count:
                failures.append("train_neg")
            if val_pos < min_class_count:
                failures.append("val_pos")
            if val_neg < min_class_count:
                failures.append("val_neg")
            keep = not failures

            diagnostics.append(
                {
                    "outer_fold": fold,
                    "inner_fold": inner_fold,
                    "n_train": len(inner_train_idx),
                    "n_train_pos": train_pos,
                    "n_train_neg": train_neg,
                    "n_validation": len(inner_val_idx),
                    "n_validation_pos": val_pos,
                    "n_validation_neg": val_neg,
                    "min_class_count": int(min_class_count),
                    "keep": keep,
                    "exclusion_reason": ",".join(failures),
                }
            )
            if keep:
                valid_inner_splits.append((inner_train_idx, inner_val_idx))

        prepared[fold] = {
            "train_idx": train_idx,
            "outer_idx": outer_idx,
            "inner_splits": valid_inner_splits,
            "n_inner_splits_total": len(splits["inner_splits"]),
        }

    return prepared, pd.DataFrame(diagnostics)


def build_features_sum(pairs, emb, g2i):
    idx1 = [g2i[g1] for g1, g2 in pairs]
    idx2 = [g2i[g2] for g1, g2 in pairs]
    return emb[idx1] + emb[idx2]


def build_features_product(pairs, emb, g2i):
    idx1 = [g2i[g1] for g1, g2 in pairs]
    idx2 = [g2i[g2] for g1, g2 in pairs]
    return emb[idx1] * emb[idx2]


def build_features_concat(pairs, emb, g2i):
    idx1 = [g2i[g1] for g1, g2 in pairs]
    idx2 = [g2i[g2] for g1, g2 in pairs]
    return np.hstack([emb[idx1], emb[idx2]])


def build_param_grid(args, model_name):
    if model_name == "svm":
        return {"svm__C": parse_float_list(args.svm_c_values)}

    if model_name == "random_forest":
        return {
            "n_estimators": parse_int_list(args.rf_n_estimators),
            "max_features": parse_rf_max_features(args.rf_max_features),
            "min_samples_leaf": parse_int_list(args.rf_min_samples_leaf),
        }

    if model_name == "mlp":
        return {
            "mlp__hidden_layer_sizes": parse_hidden_layer_sizes(
                args.mlp_hidden_layer_sizes
            ),
            "mlp__alpha": parse_float_list(args.mlp_alpha),
            "mlp__learning_rate_init": parse_float_list(args.mlp_learning_rate_init),
        }

    raise ValueError(f"Unsupported model: {model_name}")


def make_model(args, model_name, seed):
    if model_name == "svm":
        return Pipeline(
            [
                ("scale", StandardScaler()),
                ("svm", SVC(class_weight="balanced")),
            ]
        )

    if model_name == "random_forest":
        return RandomForestClassifier(
            class_weight="balanced",
            # GridSearchCV parallelizes the hyperparameter search; keep each forest
            # single-threaded to avoid n_jobs x n_jobs oversubscription.
            n_jobs=1,
            random_state=seed,
        )

    if model_name == "mlp":
        return Pipeline(
            [
                ("scale", StandardScaler()),
                (
                    "mlp",
                    MLPClassifier(
                        max_iter=args.mlp_max_iter,
                        early_stopping=args.mlp_early_stopping,
                        validation_fraction=args.mlp_validation_fraction,
                        random_state=seed,
                    ),
                ),
            ]
        )

    raise ValueError(f"Unsupported model: {model_name}")


def fit_params_for_model(model_name, y_train):
    if model_name == "mlp":
        return {"mlp__sample_weight": compute_sample_weight("balanced", y_train)}
    return {}


def model_scores(model, X):
    if hasattr(model, "decision_function"):
        return model.decision_function(X)

    probabilities = model.predict_proba(X)
    classes = list(model.classes_)
    if 1 not in classes:
        return np.full(X.shape[0], np.nan)
    return probabilities[:, classes.index(1)]


def get_scorers(k):
    pr10_scorer = make_scorer(
        precision_at_k,
        response_method=("decision_function", "predict_proba"),
        k=k,
    )
    return {
        "AUC": "roc_auc",
        "AUPRC": "average_precision",
        "PR@10": pr10_scorer,
    }


def run_model(model_name, args, X, y, filtered_pairs, idx_master, prepared_cv_splits):
    results = []
    pr_curves = {}
    predictions = {}
    bootstrap_cis = {}
    scorers = get_scorers(args.pr_k)

    for fold, splits in prepared_cv_splits.items():
        train_idx = splits["train_idx"]
        outer_idx = splits["outer_idx"]

        X_train, y_train = X[train_idx], y[train_idx]
        X_outer, y_outer = X[outer_idx], y[outer_idx]
        outer_pairs = [filtered_pairs[idx] for idx in outer_idx]

        inner_splits_mapped = splits["inner_splits"]

        print(
            f"{model_name} fold {fold}: train={len(train_idx)}, outer={len(outer_idx)}, "
            f"valid inner={len(inner_splits_mapped)}/"
            f"{splits['n_inner_splits_total']}",
            flush=True,
        )

        base = {
            "model": model_name,
            "fold": fold,
            "n_train": int(y_train.size),
            "n_outer": int(y_outer.size),
            "n_train_pos": int(np.sum(y_train == 1)),
            "n_train_neg": int(np.sum(y_train == 0)),
            "n_outer_pos": int(np.sum(y_outer == 1)),
            "n_outer_neg": int(np.sum(y_outer == 0)),
            "n_inner_splits_total": int(splits["n_inner_splits_total"]),
            "n_inner_splits_used": int(len(inner_splits_mapped)),
        }

        skip_reasons = []
        if y_train.size == 0:
            skip_reasons.append("empty_train")
        elif np.unique(y_train).size < 2:
            skip_reasons.append("single_class_train")
        if y_outer.size == 0:
            skip_reasons.append("empty_outer")
        elif np.unique(y_outer).size < 2:
            skip_reasons.append("single_class_outer")
        if len(inner_splits_mapped) < args.min_valid_inner_folds:
            skip_reasons.append("too_few_valid_inner_folds")

        if skip_reasons:
            outer_scores = np.full(y_outer.size, np.nan)
            outer_metrics = safe_binary_metrics(y_outer, outer_scores, k=args.pr_k)
            ci = bootstrap_ci(
                y_outer,
                outer_scores,
                n_bootstrap=args.n_bootstrap,
                random_state=args.random_state
                + stable_int(model_name, fold, "outer_ci"),
                k=args.pr_k,
            )
            record = {
                **base,
                "best_params": None,
                "inner_AUC": np.nan,
                "inner_AUPRC": np.nan,
                "inner_PR@10": np.nan,
                "inner_time": 0.0,
                "outer_AUC": outer_metrics["AUC"],
                "outer_AUPRC": outer_metrics["AUPRC"],
                "outer_AUPRC_baseline": outer_metrics["AUPRC_baseline"],
                "outer_AUPRC_adjusted": outer_metrics["AUPRC_adjusted"],
                "outer_PR@10": outer_metrics["PR@10"],
                "outer_eval_time": 0.0,
                "outer_time": 0.0,
                "bootstrap_time": 0.0,
                "status": "skipped",
                "status_reason": ",".join(skip_reasons),
            }
            add_prefixed_ci_columns(record, ci, prefix="outer_")
            results.append(record)
            pr_curves[fold] = make_pr_curve(y_outer, outer_scores)
            predictions[fold] = pd.DataFrame(
                {
                    "master_idx": [idx_master[idx] for idx in outer_idx],
                    "gene_a": [pair[0] for pair in outer_pairs],
                    "gene_b": [pair[1] for pair in outer_pairs],
                    "y_true": y_outer,
                    "y_score": outer_scores,
                }
            )
            bootstrap_cis[fold] = ci
            continue

        seed = args.random_state + int(fold) * 1009 + stable_int(model_name) % 1000
        grid = GridSearchCV(
            make_model(args, model_name, seed),
            param_grid=build_param_grid(args, model_name),
            scoring=scorers,
            refit="AUC",
            cv=inner_splits_mapped,
            n_jobs=args.n_jobs,
            return_train_score=False,
            error_score=np.nan,
        )

        synchronize_accelerator()
        t0_inner = time.perf_counter()
        grid.fit(X_train, y_train, **fit_params_for_model(model_name, y_train))
        synchronize_accelerator()
        inner_time = time.perf_counter() - t0_inner

        best_i = grid.best_index_
        cvres = grid.cv_results_
        best_params = grid.best_params_

        synchronize_accelerator()
        t0_outer = time.perf_counter()
        outer_scores = model_scores(grid.best_estimator_, X_outer)
        synchronize_accelerator()
        outer_metrics = safe_binary_metrics(y_outer, outer_scores, k=args.pr_k)
        pr_curve = make_pr_curve(y_outer, outer_scores)
        outer_eval_time = time.perf_counter() - t0_outer
        t0_bootstrap = time.perf_counter()
        ci = bootstrap_ci(
            y_outer,
            outer_scores,
            n_bootstrap=args.n_bootstrap,
            random_state=args.random_state + stable_int(model_name, fold, "outer_ci"),
            k=args.pr_k,
        )
        bootstrap_time = time.perf_counter() - t0_bootstrap

        record = {
            **base,
            "best_params": params_to_key(best_params),
            **best_params,
            "inner_AUC": grid.best_score_,
            "inner_AUPRC": cvres["mean_test_AUPRC"][best_i],
            "inner_PR@10": cvres["mean_test_PR@10"][best_i],
            "inner_time": inner_time,
            "outer_AUC": outer_metrics["AUC"],
            "outer_AUPRC": outer_metrics["AUPRC"],
            "outer_AUPRC_baseline": outer_metrics["AUPRC_baseline"],
            "outer_AUPRC_adjusted": outer_metrics["AUPRC_adjusted"],
            "outer_PR@10": outer_metrics["PR@10"],
            "outer_eval_time": outer_eval_time,
            "outer_time": outer_eval_time,
            "bootstrap_time": bootstrap_time,
            "status": "ok",
            "status_reason": "",
        }
        add_prefixed_ci_columns(record, ci, prefix="outer_")
        results.append(record)
        pr_curves[fold] = pr_curve
        predictions[fold] = pd.DataFrame(
            {
                "master_idx": [idx_master[idx] for idx in outer_idx],
                "gene_a": [pair[0] for pair in outer_pairs],
                "gene_b": [pair[1] for pair in outer_pairs],
                "y_true": y_outer,
                "y_score": outer_scores,
            }
        )
        bootstrap_cis[fold] = ci

    return {
        "rows": results,
        "outer_pr_curves": pr_curves,
        "outer_predictions": predictions,
        "bootstrap_ci": bootstrap_cis,
    }


def evaluate_stratified_outer_predictions(cv_splits, model_payloads, args):
    """Evaluate saved outer predictions on study and pombe homology subsets."""
    stratification_specs = (
        ("study", "study_stratified_test_idx"),
        (
            "ortholog_homology",
            "ortholog_homology_stratified_test_idx",
        ),
        (
            "training_homology",
            "training_homology_stratified_test_idx",
        ),
    )
    study_subsets = {
        "relative_understudied",
        "relative_middle",
        "relative_well_studied",
    }
    ortholog_homology_subsets = {
        "low_homology",
        "medium_homology",
        "high_homology",
    }
    training_homology_subsets = {
        "low_homology",
        "high_homology",
    }
    included_subsets = {
        "study": study_subsets,
        "ortholog_homology": ortholog_homology_subsets,
        "training_homology": training_homology_subsets,
    }
    rows = []
    pooled_predictions = {}

    for stratification, split_key in stratification_specs:
        for fold, split in cv_splits.items():
            subsets = split.get(split_key) or {}
            for subset, master_indices in subsets.items():
                if subset not in included_subsets[stratification]:
                    continue
                master_indices = set(int(index) for index in master_indices)
                for model_name, model_payload in model_payloads.items():
                    prediction_df = model_payload["outer_predictions"].get(fold)
                    if prediction_df is None:
                        prediction_df = pd.DataFrame(
                            columns=["master_idx", "y_true", "y_score"]
                        )
                    subset_predictions = prediction_df[
                        prediction_df["master_idx"].isin(master_indices)
                    ].copy()
                    y_true = subset_predictions["y_true"].to_numpy(dtype=int)
                    y_score = subset_predictions["y_score"].to_numpy(dtype=float)
                    metrics = safe_binary_metrics(y_true, y_score, k=args.pr_k)

                    if y_true.size == 0:
                        status = "empty"
                    elif metrics["n_pos"] == 0 or metrics["n_neg"] == 0:
                        status = "single_class"
                    elif not np.all(np.isfinite(y_score)):
                        status = "nonfinite_scores"
                    else:
                        status = "ok"

                    ci = bootstrap_ci(
                        y_true if status == "ok" else [],
                        y_score if status == "ok" else [],
                        n_bootstrap=args.n_bootstrap,
                        random_state=args.random_state
                        + stable_int(
                            model_name, fold, stratification, subset, "stratified_ci"
                        ),
                        k=args.pr_k,
                    )
                    record = {
                        "stratification": stratification,
                        "subset": subset,
                        "model": model_name,
                        "fold": fold,
                        "status": status,
                        **metrics,
                    }
                    add_prefixed_ci_columns(record, ci, prefix="")
                    rows.append(record)
                    if status == "ok":
                        pooled_predictions.setdefault(
                            (stratification, subset, model_name), []
                        ).append(
                            subset_predictions[["master_idx", "y_true", "y_score"]]
                        )

    detailed = pd.DataFrame(rows)
    if detailed.empty:
        return detailed, pd.DataFrame()

    summary_rows = []
    for (stratification, subset, model_name), group in detailed.groupby(
        ["stratification", "subset", "model"], sort=False
    ):
        pooled_frames = pooled_predictions.get((stratification, subset, model_name), [])
        if pooled_frames:
            pooled = pd.concat(pooled_frames, ignore_index=True).drop_duplicates(
                "master_idx"
            )
        else:
            pooled = pd.DataFrame(columns=["master_idx", "y_true", "y_score"])
        y_true = pooled["y_true"].to_numpy(dtype=int)
        y_score = pooled["y_score"].to_numpy(dtype=float)
        metrics = safe_binary_metrics(y_true, y_score, k=args.pr_k)
        status = (
            "ok"
            if y_true.size > 0
            and metrics["n_pos"] > 0
            and metrics["n_neg"] > 0
            and np.all(np.isfinite(y_score))
            else "insufficient_data"
        )
        ci = bootstrap_ci(
            y_true if status == "ok" else [],
            y_score if status == "ok" else [],
            n_bootstrap=args.n_bootstrap,
            random_state=args.random_state
            + stable_int(model_name, stratification, subset, "pooled_stratified_ci"),
            k=args.pr_k,
        )
        valid_folds = group[group["status"] == "ok"]
        record = {
            "stratification": stratification,
            "subset": subset,
            "model": model_name,
            "status": status,
            "n_folds_total": int(len(group)),
            "n_folds_valid": int(len(valid_folds)),
            "fold_AUC_mean": valid_folds["AUC"].mean(),
            "fold_AUPRC_mean": valid_folds["AUPRC"].mean(),
            "fold_AUPRC_baseline_mean": valid_folds["AUPRC_baseline"].mean(),
            "fold_AUPRC_adjusted_mean": valid_folds["AUPRC_adjusted"].mean(),
            "fold_PR_at_10_mean": valid_folds["PR@10"].mean(),
            **metrics,
        }
        add_prefixed_ci_columns(record, ci, prefix="")
        summary_rows.append(record)

    return detailed, pd.DataFrame(summary_rows)


def summarize_model(df, model_name, orig_pos, filtered_pos):
    model_df = df[df["model"] == model_name]
    if model_df.empty:
        return None
    best_params = model_df["best_params"].dropna()
    summary = {
        "model": model_name,
        "fold": "average",
        "best_params": best_params.mode().iloc[0] if not best_params.empty else None,
        "inner_AUC": model_df["inner_AUC"].mean(),
        "inner_AUPRC": model_df["inner_AUPRC"].mean(),
        "inner_PR@10": model_df["inner_PR@10"].mean(),
        "inner_time": model_df["inner_time"].mean(),
        "outer_AUC": model_df["outer_AUC"].mean(),
        "outer_AUPRC": model_df["outer_AUPRC"].mean(),
        "outer_AUPRC_baseline": model_df["outer_AUPRC_baseline"].mean(),
        "outer_AUPRC_adjusted": model_df["outer_AUPRC_adjusted"].mean(),
        "outer_PR@10": model_df["outer_PR@10"].mean(),
        "outer_eval_time": model_df["outer_eval_time"].mean(),
        "outer_time": model_df["outer_time"].mean(),
        "bootstrap_time": model_df["bootstrap_time"].mean(),
        "n_train": model_df["n_train"].mean(),
        "n_outer": model_df["n_outer"].mean(),
        "n_train_pos": model_df["n_train_pos"].mean(),
        "n_train_neg": model_df["n_train_neg"].mean(),
        "n_outer_pos": model_df["n_outer_pos"].mean(),
        "n_outer_neg": model_df["n_outer_neg"].mean(),
        "n_inner_splits_total": model_df["n_inner_splits_total"].mean(),
        "n_inner_splits_used": model_df["n_inner_splits_used"].mean(),
        "orig_pos_pairs": orig_pos,
        "filtered_pos_pairs": filtered_pos,
        "status": "average",
    }
    return summary


def parse_args():
    parser = argparse.ArgumentParser(description="Nested CV gene-pair benchmark")
    parser.add_argument(
        "--subfolder",
        required=True,
        help="Path to embedding subfolder (with embedding CSV and genelist txt)",
    )
    parser.add_argument(
        "-o",
        "--operation",
        choices=["sum", "product", "concat"],
        default="sum",
        help="How to combine pair embeddings",
    )
    parser.add_argument(
        "-d", "--out-root", required=True, help="Directory to save results"
    )
    parser.add_argument("-s", "--suffix", help="Suffix for output CSV")
    parser.add_argument(
        "--cv-pkl", required=True, help="Path to nested CV splits pickle file"
    )
    parser.add_argument(
        "--models",
        nargs="+",
        choices=["svm", "random_forest", "mlp"],
        default=["svm", "random_forest", "mlp"],
        help="Models to run",
    )
    parser.add_argument("--svm-c-values", default=C_VALUES)
    parser.add_argument("--rf-n-estimators", default="300")
    parser.add_argument("--rf-max-features", default="sqrt")
    parser.add_argument("--rf-min-samples-leaf", default="1,5")
    parser.add_argument("--mlp-hidden-layer-sizes", default="128;256,128")
    parser.add_argument("--mlp-alpha", default="0.0001,0.001")
    parser.add_argument("--mlp-learning-rate-init", default="0.001")
    parser.add_argument("--mlp-max-iter", type=int, default=300)
    parser.add_argument("--mlp-validation-fraction", type=float, default=0.1)
    parser.add_argument(
        "--no-mlp-early-stopping", dest="mlp_early_stopping", action="store_false"
    )
    parser.set_defaults(mlp_early_stopping=True)
    parser.add_argument("--n-jobs", type=int, default=N_JOBS)
    parser.add_argument("--n-bootstrap", type=int, default=1000)
    parser.add_argument("--random-state", type=int, default=42)
    parser.add_argument("--pr-k", type=int, default=10)
    parser.add_argument(
        "--min-inner-class-count",
        type=int,
        default=1,
        help=(
            "Minimum positives and negatives required in every retained inner "
            "training and validation split after embedding filtering (default: 1)"
        ),
    )
    parser.add_argument(
        "--min-valid-inner-folds",
        type=int,
        default=2,
        help="Skip an outer fold if fewer valid inner folds remain (default: 2)",
    )
    return parser.parse_args()


def main():
    args = parse_args()
    subfolder = args.subfolder.rstrip("/")
    name = os.path.basename(subfolder)
    os.makedirs(args.out_root, exist_ok=True)
    suffix = args.suffix or args.operation

    with open(args.cv_pkl, "rb") as f:
        cv_data = pickle.load(f)
    pairs = [(str(g1), str(g2)) for g1, g2 in cv_data["pairs"]]
    labels = [int(label) for label in cv_data["labels"]]
    cv_splits = cv_data["cv_splits"]

    csvs = glob.glob(os.path.join(subfolder, "*.csv"))
    if not csvs:
        raise FileNotFoundError(f"No CSV files in {subfolder}")
    emb_vals = pd.read_csv(csvs[0], header=None).values

    txts = glob.glob(os.path.join(subfolder, "*.txt"))
    if len(txts) != 1:
        raise FileNotFoundError(
            f"Expected exactly 1 .txt gene-list in {subfolder}, found {len(txts)}"
        )
    with open(txts[0]) as f:
        ref_genes = [line.strip() for line in f if line.strip()]

    if args.operation == "sum":
        build_features = build_features_sum
    elif args.operation == "product":
        build_features = build_features_product
    else:
        build_features = build_features_concat

    g2i = {gene: i for i, gene in enumerate(ref_genes)}
    fp, fl, idx_master = filter_pairs_labels(pairs, labels, ref_genes)
    if not fp:
        raise ValueError("No pairs survive filtering for this embedding!")
    X = build_features(fp, emb_vals, g2i)
    y = np.array(fl, dtype=int)

    orig_pos = int(sum(label == 1 for label in labels))
    filtered_pos = int(sum(label == 1 for label in fl))
    prepared_cv_splits, inner_split_diagnostics = prepare_cv_splits_after_filtering(
        cv_splits,
        idx_master,
        y,
        min_class_count=args.min_inner_class_count,
    )
    excluded_inner = inner_split_diagnostics.loc[~inner_split_diagnostics["keep"]]
    print(f"Processing '{name}' | Operation: {args.operation}")
    print(f"Models: {', '.join(args.models)}")
    print(f"Original positives: {orig_pos}, Filtered positives: {filtered_pos}")
    print(
        "Post-filter inner CV: "
        f"kept {int(inner_split_diagnostics['keep'].sum())}/"
        f"{len(inner_split_diagnostics)} inner folds",
        flush=True,
    )
    for row in excluded_inner.itertuples(index=False):
        print(
            f"Excluded outer {row.outer_fold} inner {row.inner_fold}: "
            f"validation pos={row.n_validation_pos}, neg={row.n_validation_neg}; "
            f"reason={row.exclusion_reason}",
            flush=True,
        )

    result_rows = []
    model_payloads = {}
    for model_name in args.models:
        model_payload = run_model(
            model_name, args, X, y, fp, idx_master, prepared_cv_splits
        )
        result_rows.extend(model_payload["rows"])
        model_payloads[model_name] = model_payload

    fold_df = pd.DataFrame(result_rows)
    fold_df["orig_pos_pairs"] = orig_pos
    fold_df["filtered_pos_pairs"] = filtered_pos

    summaries = [
        summarize_model(fold_df, model_name, orig_pos, filtered_pos)
        for model_name in args.models
    ]
    summaries = [summary for summary in summaries if summary is not None]
    df = fold_df.copy()
    if summaries:
        df = pd.concat([df, pd.DataFrame(summaries)], ignore_index=True, sort=False)

    wilcoxon_results = paired_wilcoxon_comparisons(
        fold_df,
        metrics=(
            "outer_AUC",
            "outer_AUPRC",
            "outer_AUPRC_adjusted",
            "outer_PR@10",
        ),
    )
    stratified_details, stratified_summary = evaluate_stratified_outer_predictions(
        cv_splits, model_payloads, args
    )

    out_csv = os.path.join(args.out_root, f"{name}_{suffix}.csv")
    df.to_csv(out_csv, index=False)

    wilcoxon_csv = os.path.join(args.out_root, f"{name}_{suffix}_wilcoxon.csv")
    wilcoxon_results.to_csv(wilcoxon_csv, index=False)

    inner_diagnostics_csv = os.path.join(
        args.out_root, f"{name}_{suffix}_inner_split_diagnostics.csv"
    )
    inner_split_diagnostics.to_csv(inner_diagnostics_csv, index=False)

    stratified_csvs = []
    for stratification in (
        "study",
        "ortholog_homology",
        "training_homology",
    ):
        detail_subset = (
            stratified_details[stratified_details["stratification"] == stratification]
            if not stratified_details.empty
            else pd.DataFrame()
        )
        summary_subset = (
            stratified_summary[stratified_summary["stratification"] == stratification]
            if not stratified_summary.empty
            else pd.DataFrame()
        )
        if detail_subset.empty:
            continue
        detail_csv = os.path.join(
            args.out_root, f"{name}_{suffix}_{stratification}_stratified.csv"
        )
        summary_csv = os.path.join(
            args.out_root,
            f"{name}_{suffix}_{stratification}_stratified_summary.csv",
        )
        detail_subset.to_csv(detail_csv, index=False)
        summary_subset.to_csv(summary_csv, index=False)
        stratified_csvs.extend([detail_csv, summary_csv])

    rich_results = {
        "schema_version": "gene_pair_benchmark_results_v3",
        "embedding": {
            "subfolder": subfolder,
            "name": name,
            "embedding_csv": csvs[0],
            "gene_list_txt": txts[0],
            "n_embedding_genes": len(ref_genes),
            "embedding_dim": int(emb_vals.shape[1]),
        },
        "split_schema_version": cv_data.get("schema_version"),
        "split_task": cv_data.get("task"),
        "split_metadata": cv_data.get("metadata", {}),
        "operation": args.operation,
        "models": args.models,
        "settings": {
            "n_bootstrap": args.n_bootstrap,
            "random_state": args.random_state,
            "pr_k": args.pr_k,
            "n_jobs": args.n_jobs,
            "min_inner_class_count": args.min_inner_class_count,
            "min_valid_inner_folds": args.min_valid_inner_folds,
            "AUPRC_baseline_definition": "n_pos / (n_pos + n_neg)",
            "AUPRC_adjusted_definition": ("log2(AUPRC / AUPRC_baseline)"),
        },
        "orig_pos_pairs": orig_pos,
        "filtered_pos_pairs": filtered_pos,
        "inner_split_diagnostics": inner_split_diagnostics,
        "fold_results": fold_df,
        "summary": df,
        "model_payloads": model_payloads,
        "wilcoxon": wilcoxon_results,
        "stratified_results": stratified_details,
        "stratified_summary": stratified_summary,
    }
    out_pkl = os.path.join(args.out_root, f"{name}_{suffix}_results.pkl")
    with open(out_pkl, "wb") as handle:
        pickle.dump(rich_results, handle)

    print("\nResults:")
    print(df.to_string(index=False))
    print(f"\nSaved to {out_csv}")
    print(f"Saved Wilcoxon results to {wilcoxon_csv}")
    print(f"Saved inner-split diagnostics to {inner_diagnostics_csv}")
    for path in stratified_csvs:
        print(f"Saved stratified results to {path}")
    print(f"Saved rich results to {out_pkl}")


if __name__ == "__main__":
    main()
