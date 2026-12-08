#!/usr/bin/env python
import os

import argparse
import itertools
import time

import numpy as np
import pandas as pd
from sklearn.neural_network import MLPClassifier
from sklearn.pipeline import Pipeline
from sklearn.preprocessing import StandardScaler

from gene_level_common import (
    add_ci_columns,
    bootstrap_ci,
    evaluate_study_stratified_predictions,
    filter_terms_by_fold_class_count,
    load_embedding,
    load_gene_level_splits,
    make_pr_curve,
    nanmean,
    paired_wilcoxon_comparisons,
    params_to_key,
    parse_float_list,
    safe_binary_metrics,
    save_pickle,
    select_best_record,
    stable_seed,
)

METRICS = ("AUC", "AUPRC", "AUPRC_adjusted", "PR@10")


def parse_args():
    parser = argparse.ArgumentParser(
        description="Multi-label MLP gene-level benchmark trained jointly across terms"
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
        "--hidden-layer-sizes",
        default="256",
        help="Semicolon-separated layer specs, e.g. '256;512;256,128'",
    )
    parser.add_argument("--alphas", default="0.0001,0.001")
    parser.add_argument("--learning-rates", default="0.001")
    parser.add_argument("--max-iter", type=int, default=300)
    parser.add_argument("--early-stopping", action="store_true")
    parser.add_argument("--n-iter-no-change", type=int, default=20)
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
    parser.add_argument(
        "--keep-unlabeled-training-genes",
        action="store_true",
        help=(
            "Keep genes with no explicit labels in the training folds as all-zero rows. "
            "By default they are dropped."
        ),
    )
    return parser.parse_args()


def parse_hidden_layer_specs(text):
    specs = []
    for raw_spec in text.split(";"):
        raw_spec = raw_spec.strip()
        if not raw_spec:
            continue
        specs.append(
            tuple(int(value.strip()) for value in raw_spec.split(",") if value.strip())
        )
    return specs


def build_param_grid(args):
    return [
        {
            "hidden_layer_sizes": hidden_layer_sizes,
            "alpha": alpha,
            "learning_rate_init": learning_rate,
        }
        for hidden_layer_sizes, alpha, learning_rate in itertools.product(
            parse_hidden_layer_specs(args.hidden_layer_sizes),
            parse_float_list(args.alphas),
            parse_float_list(args.learning_rates),
        )
    ]


def make_mlp(params, args, seed):
    return Pipeline(
        [
            ("scale", StandardScaler()),
            (
                "mlp",
                MLPClassifier(
                    hidden_layer_sizes=params["hidden_layer_sizes"],
                    alpha=params["alpha"],
                    learning_rate_init=params["learning_rate_init"],
                    max_iter=args.max_iter,
                    early_stopping=args.early_stopping,
                    n_iter_no_change=args.n_iter_no_change,
                    random_state=seed,
                ),
            ),
        ]
    )


def split_genes(split_data, split_names):
    genes = set()
    for split_name in split_names:
        genes.update(
            str(gene) for gene in split_data["global_splits"].get(split_name, [])
        )

    if genes:
        return sorted(genes)

    for term in split_data["terms"]:
        for split_name in split_names:
            df = split_data["term_splits"][term][split_name]
            genes.update(df["gene"].tolist())
    return sorted(genes)


def build_label_matrix(
    split_data,
    embedding_df,
    terms,
    split_names,
    drop_unlabeled_rows=False,
):
    genes = [
        gene
        for gene in split_genes(split_data, split_names)
        if gene in embedding_df.index
    ]
    gene_to_row = {gene: idx for idx, gene in enumerate(genes)}
    X = (
        embedding_df.loc[genes].to_numpy()
        if genes
        else np.empty((0, embedding_df.shape[1]))
    )
    y = np.zeros((len(genes), len(terms)), dtype=int)
    label_mask = np.zeros((len(genes), len(terms)), dtype=bool)

    for term_idx, term in enumerate(terms):
        split_dfs = [
            split_data["term_splits"][term][split_name]
            for split_name in split_names
            if split_name in split_data["term_splits"][term]
        ]
        if not split_dfs:
            continue
        term_df = pd.concat(split_dfs, ignore_index=True)
        if term_df.empty:
            continue
        term_df = term_df[term_df["gene"].isin(gene_to_row)]
        if term_df.empty:
            continue

        # If duplicate labels appear for a gene-term pair, a positive label wins.
        labels_by_gene = term_df.groupby("gene")["result"].max()
        rows = [gene_to_row[gene] for gene in labels_by_gene.index]
        y[rows, term_idx] = labels_by_gene.values.astype(int)
        label_mask[rows, term_idx] = True

    if drop_unlabeled_rows and label_mask.size:
        keep = label_mask.any(axis=1)
        X = X[keep]
        y = y[keep]
        label_mask = label_mask[keep]
        genes = [gene for gene, keep_gene in zip(genes, keep) if keep_gene]

    return {
        "X": X,
        "y": y,
        "label_mask": label_mask,
        "genes": genes,
        "split_names": tuple(split_names),
    }


def multilabel_scores(model, X, n_terms):
    proba = model.predict_proba(X)
    estimator = model.named_steps["mlp"] if isinstance(model, Pipeline) else model
    classes = getattr(estimator, "classes_", None)

    if isinstance(proba, list):
        columns = []
        for output_idx, output_proba in enumerate(proba):
            output_proba = np.asarray(output_proba)
            output_classes = None
            if isinstance(classes, (list, tuple)) and output_idx < len(classes):
                output_classes = list(classes[output_idx])

            if output_proba.ndim == 1:
                columns.append(output_proba)
            elif output_classes is not None and 1 in output_classes:
                columns.append(output_proba[:, output_classes.index(1)])
            elif output_classes is not None and 1 not in output_classes:
                columns.append(np.zeros(output_proba.shape[0]))
            elif output_proba.shape[1] == 1:
                columns.append(output_proba[:, 0])
            else:
                columns.append(output_proba[:, 1])
        return np.vstack(columns).T

    proba = np.asarray(proba)
    if n_terms == 1 and proba.ndim == 2 and proba.shape[1] == 2:
        return proba[:, 1:2]
    if proba.ndim != 2 or proba.shape[1] != n_terms:
        raise ValueError(
            f"Expected prediction matrix with {n_terms} columns, got shape {proba.shape}"
        )
    return proba


def evaluate_multilabel_predictions(
    terms,
    y_true,
    scores,
    label_mask,
    args,
    include_curves=False,
    include_ci=False,
    seed_prefix="eval",
):
    term_records = []
    pr_curves = {}
    cis = {}
    bootstrap_time = 0.0

    for term_idx, term in enumerate(terms):
        mask = label_mask[:, term_idx]
        y_term = y_true[mask, term_idx]
        scores_term = scores[mask, term_idx]
        metrics = safe_binary_metrics(y_term, scores_term, k=args.pr_k)
        record = {"task_term": term, **metrics}

        if include_ci:
            ci_start = time.time()
            ci = bootstrap_ci(
                y_term,
                scores_term,
                n_bootstrap=args.n_bootstrap,
                random_state=stable_seed(args.random_state, seed_prefix, term),
                k=args.pr_k,
            )
            bootstrap_time += time.time() - ci_start
            add_ci_columns(record, ci)
            cis[term] = ci
        if include_curves:
            pr_curves[term] = make_pr_curve(y_term, scores_term)

        term_records.append(record)

    term_results = pd.DataFrame(term_records)
    explicit = label_mask
    y_micro = y_true[explicit]
    scores_micro = scores[explicit]
    micro_metrics = safe_binary_metrics(y_micro, scores_micro, k=args.pr_k)
    summary = {
        "macro_AUC": nanmean(term_results["AUC"].values),
        "macro_AUPRC": nanmean(term_results["AUPRC"].values),
        "macro_AUPRC_baseline": nanmean(term_results["AUPRC_baseline"].values),
        "macro_AUPRC_adjusted": nanmean(term_results["AUPRC_adjusted"].values),
        "macro_PR@10": nanmean(term_results["PR@10"].values),
        "micro_AUC": micro_metrics["AUC"],
        "micro_AUPRC": micro_metrics["AUPRC"],
        "micro_AUPRC_baseline": micro_metrics["AUPRC_baseline"],
        "micro_AUPRC_adjusted": micro_metrics["AUPRC_adjusted"],
        "micro_PR@10": micro_metrics["PR@10"],
        "n_explicit_labels": int(np.sum(label_mask)),
        "n_terms": int(len(terms)),
    }

    if include_ci:
        ci_start = time.time()
        cis["micro"] = bootstrap_ci(
            y_micro,
            scores_micro,
            n_bootstrap=args.n_bootstrap,
            random_state=stable_seed(args.random_state, seed_prefix, "micro"),
            k=args.pr_k,
        )
        bootstrap_time += time.time() - ci_start
        summary["bootstrap_time"] = bootstrap_time
    if include_curves:
        pr_curves["micro"] = make_pr_curve(y_micro, scores_micro)

    return term_results, summary, pr_curves, cis


def precompute_cv_matrices(split_data, embedding_df, terms, args):
    drop_unlabeled = not args.keep_unlabeled_training_genes
    return [
        {
            "fold": "fold1",
            "train": build_label_matrix(
                split_data, embedding_df, terms, ("fold2", "fold3"), drop_unlabeled
            ),
            "test": build_label_matrix(
                split_data, embedding_df, terms, ("fold1",), drop_unlabeled_rows=False
            ),
        },
        {
            "fold": "fold2",
            "train": build_label_matrix(
                split_data, embedding_df, terms, ("fold1", "fold3"), drop_unlabeled
            ),
            "test": build_label_matrix(
                split_data, embedding_df, terms, ("fold2",), drop_unlabeled_rows=False
            ),
        },
        {
            "fold": "fold3",
            "train": build_label_matrix(
                split_data, embedding_df, terms, ("fold1", "fold2"), drop_unlabeled
            ),
            "test": build_label_matrix(
                split_data, embedding_df, terms, ("fold3",), drop_unlabeled_rows=False
            ),
        },
    ]


def evaluate_param(params, cv_matrices, terms, args):
    fold_records = []
    fold_pr_curves = {}

    for fold_data in cv_matrices:
        train = fold_data["train"]
        test = fold_data["test"]
        start_time = time.time()
        param_key = params_to_key(params)
        base_record = {
            "fold": fold_data["fold"],
            "model": "multilabel_mlp",
            "params": param_key,
            **params,
            "n_train_genes": int(train["X"].shape[0]),
            "n_test_genes": int(test["X"].shape[0]),
            "n_train_explicit_labels": int(np.sum(train["label_mask"])),
            "n_test_explicit_labels": int(np.sum(test["label_mask"])),
        }

        if (
            train["X"].shape[0] == 0
            or test["X"].shape[0] == 0
            or np.unique(train["y"]).size < 2
        ):
            record = {
                **base_record,
                "AUC": np.nan,
                "AUPRC": np.nan,
                "AUPRC_baseline": np.nan,
                "AUPRC_adjusted": np.nan,
                "PR@10": np.nan,
                "micro_AUC": np.nan,
                "micro_AUPRC": np.nan,
                "micro_AUPRC_baseline": np.nan,
                "micro_AUPRC_adjusted": np.nan,
                "micro_PR@10": np.nan,
                "fold_eval_time": 0.0,
                "fold_time": time.time() - start_time,
                "status": "skipped",
            }
            fold_records.append(record)
            fold_pr_curves[fold_data["fold"]] = {}
            continue

        seed = stable_seed(args.random_state, "mlp", param_key, fold_data["fold"])
        model = make_mlp(params, args, seed)
        model.fit(train["X"], train["y"])
        eval_start = time.time()
        scores = multilabel_scores(model, test["X"], len(terms))
        term_results, summary, curves, _ = evaluate_multilabel_predictions(
            terms,
            test["y"],
            scores,
            test["label_mask"],
            args,
            include_curves=True,
            include_ci=False,
            seed_prefix=f"cv_{fold_data['fold']}",
        )
        fold_eval_time = time.time() - eval_start

        record = {
            **base_record,
            "AUC": summary["macro_AUC"],
            "AUPRC": summary["macro_AUPRC"],
            "AUPRC_baseline": summary["macro_AUPRC_baseline"],
            "AUPRC_adjusted": summary["macro_AUPRC_adjusted"],
            "PR@10": summary["macro_PR@10"],
            "micro_AUC": summary["micro_AUC"],
            "micro_AUPRC": summary["micro_AUPRC"],
            "micro_AUPRC_baseline": summary["micro_AUPRC_baseline"],
            "micro_AUPRC_adjusted": summary["micro_AUPRC_adjusted"],
            "micro_PR@10": summary["micro_PR@10"],
            "fold_eval_time": fold_eval_time,
            "fold_time": time.time() - start_time,
            "status": "ok",
        }
        fold_records.append(record)
        fold_pr_curves[fold_data["fold"]] = {
            "term_results": term_results,
            "curves": curves,
        }

    aggregate = {
        "model": "multilabel_mlp",
        "params": params_to_key(params),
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
        "micro_AUC": nanmean([record["micro_AUC"] for record in fold_records]),
        "micro_AUPRC": nanmean([record["micro_AUPRC"] for record in fold_records]),
        "micro_AUPRC_baseline": nanmean(
            [record["micro_AUPRC_baseline"] for record in fold_records]
        ),
        "micro_AUPRC_adjusted": nanmean(
            [record["micro_AUPRC_adjusted"] for record in fold_records]
        ),
        "micro_PR@10": nanmean([record["micro_PR@10"] for record in fold_records]),
        "avg_fold_eval_time": nanmean(
            [record["fold_eval_time"] for record in fold_records]
        ),
        "avg_fold_time": nanmean([record["fold_time"] for record in fold_records]),
        "n_valid_folds": int(sum(record["status"] == "ok" for record in fold_records)),
    }
    return aggregate, fold_records, fold_pr_curves


def final_holdout_eval(best_params, split_data, embedding_df, terms, args):
    drop_unlabeled = not args.keep_unlabeled_training_genes
    train = build_label_matrix(
        split_data,
        embedding_df,
        terms,
        ("fold1", "fold2", "fold3"),
        drop_unlabeled_rows=drop_unlabeled,
    )
    holdout = build_label_matrix(
        split_data, embedding_df, terms, ("holdout",), drop_unlabeled_rows=False
    )

    start_time = time.time()
    if (
        train["X"].shape[0] == 0
        or holdout["X"].shape[0] == 0
        or np.unique(train["y"]).size < 2
    ):
        eval_start = time.time()
        scores = np.full(holdout["y"].shape, np.nan)
        status = "skipped"
    else:
        seed = stable_seed(
            args.random_state, "mlp", params_to_key(best_params), "holdout"
        )
        model = make_mlp(best_params, args, seed)
        model.fit(train["X"], train["y"])
        eval_start = time.time()
        scores = multilabel_scores(model, holdout["X"], len(terms))
        status = "ok"

    term_results, summary, curves, cis = evaluate_multilabel_predictions(
        terms,
        holdout["y"],
        scores,
        holdout["label_mask"],
        args,
        include_curves=True,
        include_ci=True,
        seed_prefix="holdout",
    )
    bootstrap_time = summary.pop("bootstrap_time", 0.0)
    holdout_eval_time = time.time() - eval_start - bootstrap_time
    holdout_time = time.time() - start_time - bootstrap_time
    term_results.insert(0, "model", "multilabel_mlp")
    term_results.insert(1, "params", params_to_key(best_params))
    for key, value in best_params.items():
        term_results[key] = str(value) if isinstance(value, tuple) else value

    summary.update(
        {
            "model": "multilabel_mlp",
            "params": params_to_key(best_params),
            "holdout_eval_time": holdout_eval_time,
            "holdout_time": holdout_time,
            "bootstrap_time": bootstrap_time,
            "status": status,
            "n_train_genes": int(train["X"].shape[0]),
            "n_holdout_genes": int(holdout["X"].shape[0]),
            "n_train_explicit_labels": int(np.sum(train["label_mask"])),
            "n_holdout_explicit_labels": int(np.sum(holdout["label_mask"])),
        }
    )
    return {
        "term_results": term_results,
        "summary": summary,
        "pr_curves": curves,
        "bootstrap_ci": cis,
        "predictions": {
            "genes": holdout["genes"],
            "terms": terms,
            "y_true": holdout["y"],
            "scores": scores,
            "label_mask": holdout["label_mask"],
        },
    }


def write_summary_csvs(results, out_root, base):
    term_summary = results["holdout_term_results"]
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
    ]
    term_columns = [col for col in term_columns if col in term_summary.columns]

    term_out = os.path.join(out_root, f"{base}_multilabel_mlp_holdout_terms.csv")
    term_summary[term_columns].to_csv(term_out, index=False)

    summary_out = os.path.join(out_root, f"{base}_multilabel_mlp_summary.csv")
    pd.DataFrame([results["holdout_summary"]]).to_csv(summary_out, index=False)
    output_paths = [term_out, summary_out]

    study_terms = results.get("study_stratified_term_results", pd.DataFrame())
    study_summary = results.get("study_stratified_summary", pd.DataFrame())
    if not study_terms.empty:
        study_terms_out = os.path.join(
            out_root, f"{base}_multilabel_mlp_study_stratified_terms.csv"
        )
        study_summary_out = os.path.join(
            out_root, f"{base}_multilabel_mlp_study_stratified_summary.csv"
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
    terms = split_data["terms"]
    cv_matrices = precompute_cv_matrices(split_data, embedding_df, terms, args)

    param_grid = build_param_grid(args)
    param_results = []
    param_payloads = {}
    for params in param_grid:
        print(f"multilabel_mlp params={params_to_key(params)}", flush=True)
        aggregate, fold_records, fold_pr_curves = evaluate_param(
            params, cv_matrices, terms, args
        )
        param_results.append(aggregate)
        param_payloads[aggregate["params"]] = {
            "params": params,
            "fold_records": fold_records,
            "fold_pr_curves": fold_pr_curves,
        }

    best_record = select_best_record(param_results)
    if best_record is None:
        raise RuntimeError("No MLP hyperparameter settings were evaluated")

    best_payload = param_payloads[best_record["params"]]
    holdout = final_holdout_eval(
        best_payload["params"], split_data, embedding_df, terms, args
    )

    holdout_predictions = holdout["predictions"]
    prediction_frames = {}
    for term_idx, term in enumerate(holdout_predictions["terms"]):
        mask = holdout_predictions["label_mask"][:, term_idx]
        prediction_frames[term] = pd.DataFrame(
            {
                "gene": [
                    gene
                    for gene, is_explicit in zip(holdout_predictions["genes"], mask)
                    if is_explicit
                ],
                "y_true": holdout_predictions["y_true"][mask, term_idx],
                "y_score": holdout_predictions["scores"][mask, term_idx],
            }
        )
    study_terms, study_summary = evaluate_study_stratified_predictions(
        split_data,
        prediction_frames,
        model_name="multilabel_mlp",
        n_bootstrap=args.n_bootstrap,
        random_state=args.random_state,
        k=args.pr_k,
        min_class_count=1,
    )

    term_summary = holdout["term_results"].set_index("task_term")
    wilcoxon_results = paired_wilcoxon_comparisons(
        {"multilabel_mlp": term_summary}, metrics=METRICS
    )

    results = {
        "schema_version": "gene_level_multilabel_mlp_results_v2",
        "embedding": embedding_meta,
        "split_schema_version": split_data["schema_version"],
        "split_task": split_data["task"],
        "split_metadata": split_data["metadata"],
        "original_terms": original_terms,
        "terms": terms,
        "removed_terms": removed_terms,
        "term_filter_diagnostics": term_filter_diagnostics,
        "settings": {
            "n_bootstrap": args.n_bootstrap,
            "random_state": args.random_state,
            "pr_k": args.pr_k,
            "min_class_count_per_fold": args.min_class_count_per_fold,
            "holdout_genes": args.holdout_genes,
            "hidden_layer_sizes": args.hidden_layer_sizes,
            "alphas": args.alphas,
            "learning_rates": args.learning_rates,
            "max_iter": args.max_iter,
            "early_stopping": args.early_stopping,
            "AUPRC_baseline_definition": "n_pos / (n_pos + n_neg)",
            "AUPRC_adjusted_definition": ("log2(AUPRC / AUPRC_baseline)"),
            "missing_label_policy": (
                "unlabeled training genes kept as all-zero rows"
                if args.keep_unlabeled_training_genes
                else "drop genes with no explicit labels; missing term labels are 0"
            ),
        },
        "cv_param_results": pd.DataFrame(param_results),
        "cv_fold_results": pd.DataFrame(best_payload["fold_records"]),
        "cv_pr_curves": best_payload["fold_pr_curves"],
        "best_params": best_payload["params"],
        "holdout_summary": holdout["summary"],
        "holdout_term_results": holdout["term_results"],
        "holdout_pr_curves": holdout["pr_curves"],
        "holdout_bootstrap_ci": holdout["bootstrap_ci"],
        "holdout_predictions": holdout["predictions"],
        "study_stratified_term_results": study_terms,
        "study_stratified_summary": study_summary,
        "wilcoxon": wilcoxon_results,
    }

    base = embedding_meta["name"]
    out_path = os.path.join(args.out_root, f"{base}_multilabel_mlp_results.pkl")
    save_pickle(results, out_path)
    summary_csvs = write_summary_csvs(results, args.out_root, base)
    filter_out = os.path.join(
        args.out_root, f"{base}_multilabel_mlp_term_filter_diagnostics.csv"
    )
    term_filter_diagnostics.to_csv(filter_out, index=False)

    print(
        "Saved multilabel MLP results to "
        f"{out_path} | holdout macro AUC={holdout['summary']['macro_AUC']:.4f} "
        f"macro AUPRC={holdout['summary']['macro_AUPRC']:.4f}",
        flush=True,
    )
    print("Saved summary CSVs to " + ", ".join(summary_csvs), flush=True)
    print(f"Saved term-filter diagnostics to {filter_out}", flush=True)


if __name__ == "__main__":
    main()
