import glob
import hashlib
import itertools
import json
import os
import pickle

import numpy as np
import pandas as pd
from scipy.stats import wilcoxon
from sklearn.metrics import (
    average_precision_score,
    precision_recall_curve,
    roc_auc_score,
)

SPLIT_NAMES = ("fold1", "fold2", "fold3", "holdout")
STUDY_EVAL_SPLITS = (
    "holdout_relative_understudied",
    "holdout_relative_middle",
    "holdout_relative_well_studied",
)


def stable_seed(*parts, base_seed=0):
    text = "::".join(str(part) for part in parts)
    digest = hashlib.md5(text.encode("utf-8")).hexdigest()
    return (int(digest[:8], 16) + int(base_seed)) % (2**31 - 1)


def load_pickle(path):
    with open(path, "rb") as handle:
        return pickle.load(handle)


def save_pickle(obj, path):
    with open(path, "wb") as handle:
        pickle.dump(obj, handle)


def load_embedding(subfolder):
    subfolder = subfolder.rstrip("/")
    csvs = sorted(glob.glob(os.path.join(subfolder, "*.csv")))
    if not csvs:
        raise FileNotFoundError(f"No CSV file found in {subfolder}")

    txts = sorted(glob.glob(os.path.join(subfolder, "*.txt")))
    if len(txts) != 1:
        raise FileNotFoundError(
            f"Expected exactly one .txt gene list in {subfolder}, found {len(txts)}"
        )

    emb = pd.read_csv(csvs[0], header=None).values
    with open(txts[0]) as handle:
        genes = [line.strip() for line in handle if line.strip()]

    if emb.shape[0] != len(genes):
        raise ValueError(
            f"Embedding row count ({emb.shape[0]}) does not match gene list "
            f"length ({len(genes)}) for {subfolder}"
        )

    embedding_df = pd.DataFrame(emb, index=pd.Index(genes, name="gene"))
    metadata = {
        "subfolder": subfolder,
        "name": os.path.basename(subfolder),
        "embedding_csv": csvs[0],
        "gene_list_txt": txts[0],
        "n_embedding_genes": int(embedding_df.shape[0]),
        "embedding_dim": int(embedding_df.shape[1]),
    }
    return embedding_df, metadata


def _coerce_split_df(value):
    if value is None:
        return pd.DataFrame(columns=["gene", "result"])
    if isinstance(value, pd.DataFrame):
        df = value.copy()
    else:
        df = pd.DataFrame(value)

    if df.empty:
        return pd.DataFrame(columns=["gene", "result"])
    if "gene" not in df.columns or "result" not in df.columns:
        raise ValueError("Split data must contain 'gene' and 'result' columns")

    df = df[["gene", "result"]].copy()
    df["gene"] = df["gene"].astype(str)
    df["result"] = df["result"].astype(int)
    return df.reset_index(drop=True)


def _split_value(mapping, split_name):
    aliases = {
        "fold1": ("fold1", "fold_1", "cv_fold1", "cv_fold_1"),
        "fold2": ("fold2", "fold_2", "cv_fold2", "cv_fold_2"),
        "fold3": ("fold3", "fold_3", "cv_fold3", "cv_fold_3"),
        "holdout": ("holdout", "test", "heldout"),
    }
    for alias in aliases[split_name]:
        if alias in mapping:
            return mapping[alias]
    return None


def _legacy_global_splits(term_splits):
    global_splits = {}
    for split_name in SPLIT_NAMES:
        genes = set()
        for splits in term_splits.values():
            df = splits[split_name]
            genes.update(df["gene"].tolist())
        global_splits[split_name] = sorted(genes)
    return global_splits


def _load_legacy_splits(cv_fold1_pkl, cv_fold2_pkl, cv_fold3_pkl, holdout_pkl):
    cv_fold1_dict = load_pickle(cv_fold1_pkl)
    cv_fold2_dict = load_pickle(cv_fold2_pkl)
    cv_fold3_dict = load_pickle(cv_fold3_pkl)
    holdout_dict = load_pickle(holdout_pkl)

    terms = list(holdout_dict.keys())
    term_splits = {}
    for term in terms:
        if (
            term not in cv_fold1_dict
            or term not in cv_fold2_dict
            or term not in cv_fold3_dict
        ):
            raise KeyError(f"Term {term} is missing from one or more CV fold files")
        term_splits[term] = {
            "fold1": _coerce_split_df(cv_fold1_dict[term]),
            "fold2": _coerce_split_df(cv_fold2_dict[term]),
            "fold3": _coerce_split_df(cv_fold3_dict[term]),
            "holdout": _coerce_split_df(holdout_dict[term]),
        }

    return {
        "schema_version": "legacy_gene_level_four_pickles",
        "task": None,
        "terms": terms,
        "term_splits": term_splits,
        "global_splits": _legacy_global_splits(term_splits),
        "stratified_term_splits": {},
        "stratified_global_splits": {},
        "study_strata_by_gene": {},
        "labels": None,
        "metadata": {
            "cv_fold1_pkl": cv_fold1_pkl,
            "cv_fold2_pkl": cv_fold2_pkl,
            "cv_fold3_pkl": cv_fold3_pkl,
            "holdout_pkl": holdout_pkl,
        },
    }


def _load_schema_v2_splits(payload):
    labels = payload.get("labels") or {}
    pos_by_term = labels.get("positive_genes_by_term") or {}
    neg_by_term = labels.get("negative_genes_by_term") or {}
    raw_per_term = payload.get("per_term_splits") or {}

    terms = list(
        payload.get("terms")
        or raw_per_term.keys()
        or sorted(set(pos_by_term.keys()) | set(neg_by_term.keys()))
    )
    raw_global_splits = payload.get("splits", {})
    global_splits = {
        split_name: [
            str(gene) for gene in (_split_value(raw_global_splits, split_name) or [])
        ]
        for split_name in SPLIT_NAMES
    }

    term_splits = {}
    if raw_per_term:
        for term in terms:
            raw_splits = raw_per_term.get(term, {})
            term_splits[term] = {
                split_name: _coerce_split_df(_split_value(raw_splits, split_name))
                for split_name in SPLIT_NAMES
            }
    else:
        for term in terms:
            pos = set(str(gene) for gene in pos_by_term.get(term, []))
            neg = set(str(gene) for gene in neg_by_term.get(term, []))
            term_splits[term] = {}
            for split_name in SPLIT_NAMES:
                rows = []
                for gene in global_splits[split_name]:
                    if gene in pos:
                        rows.append({"gene": gene, "result": 1})
                    elif gene in neg:
                        rows.append({"gene": gene, "result": 0})
                term_splits[term][split_name] = _coerce_split_df(rows)

    if not any(global_splits.values()):
        global_splits = _legacy_global_splits(term_splits)

    raw_stratified_global = payload.get("stratified_splits") or {}
    stratified_global_splits = {
        str(split_name): [str(gene) for gene in genes]
        for split_name, genes in raw_stratified_global.items()
    }

    raw_stratified_term = payload.get("stratified_eval_splits") or {}
    stratified_term_splits = {}
    for term in terms:
        raw_splits = raw_stratified_term.get(term, {})
        if raw_splits:
            stratified_term_splits[term] = {
                str(split_name): _coerce_split_df(split_value)
                for split_name, split_value in raw_splits.items()
            }

    return {
        "schema_version": payload.get("schema_version", "gene_level_v2"),
        "task": payload.get("task"),
        "terms": terms,
        "term_splits": term_splits,
        "global_splits": global_splits,
        "stratified_term_splits": stratified_term_splits,
        "stratified_global_splits": stratified_global_splits,
        "study_strata_by_gene": payload.get("study_strata_by_gene", {}),
        "labels": labels,
        "metadata": payload.get("metadata", {}),
    }


def load_gene_level_splits(
    splits_pkl=None,
    cv_fold1_pkl=None,
    cv_fold2_pkl=None,
    cv_fold3_pkl=None,
    holdout_pkl=None,
    holdout_genes=None,
):
    if splits_pkl:
        payload = load_pickle(splits_pkl)
        schema_version = str(payload.get("schema_version", ""))
        if schema_version.startswith("gene_level_v2"):
            split_data = _load_schema_v2_splits(payload)
        else:
            raise ValueError(
                f"Unsupported split schema in {splits_pkl}: {schema_version!r}. "
                "Expected schema_version='gene_level_v2'."
            )
    else:
        required = [cv_fold1_pkl, cv_fold2_pkl, cv_fold3_pkl, holdout_pkl]
        if any(path is None for path in required):
            raise ValueError(
                "Provide either --splits-pkl or all legacy split files: "
                "--cv-fold1-pkl, --cv-fold2-pkl, --cv-fold3-pkl, --holdout-pkl"
            )
        split_data = _load_legacy_splits(
            cv_fold1_pkl, cv_fold2_pkl, cv_fold3_pkl, holdout_pkl
        )

    if holdout_genes is not None:
        with open(holdout_genes) as handle:
            allowed = {line.strip() for line in handle if line.strip()}
        if not allowed:
            raise ValueError("--holdout-genes must contain at least one gene")

        def restrict(df):
            return df[df["gene"].isin(allowed)].reset_index(drop=True)

        # Restrict evaluation only; never move excluded genes into training folds.
        for splits in split_data["term_splits"].values():
            splits["holdout"] = restrict(splits["holdout"])
        split_data["global_splits"]["holdout"] = [
            gene for gene in split_data["global_splits"]["holdout"] if gene in allowed
        ]
        for splits in split_data["stratified_term_splits"].values():
            for name in splits:
                if name.startswith("holdout_"):
                    splits[name] = restrict(splits[name])
        for name, genes in split_data["stratified_global_splits"].items():
            if name.startswith("holdout_"):
                split_data["stratified_global_splits"][name] = [
                    gene for gene in genes if gene in allowed
                ]
        split_data["metadata"] = {
            **split_data["metadata"],
            "holdout_gene_file": str(holdout_genes),
        }
    return split_data


def get_xy(df, embedding_df, return_genes=False):
    if df is None or df.empty:
        X = np.empty((0, embedding_df.shape[1]))
        y = np.array([], dtype=int)
        genes = []
    else:
        df = _coerce_split_df(df)
        filtered = df[df["gene"].isin(embedding_df.index)].reset_index(drop=True)
        genes = filtered["gene"].tolist()
        X = (
            embedding_df.loc[genes].to_numpy()
            if genes
            else np.empty((0, embedding_df.shape[1]))
        )
        y = filtered["result"].to_numpy(dtype=int)

    if return_genes:
        return X, y, genes
    return X, y


def filter_terms_by_fold_class_count(
    split_data,
    embedding_df,
    min_class_count=3,
    fold_names=("fold1", "fold2", "fold3", "holdout"),
):
    """Remove terms with too few post-embedding labels in a CV fold or holdout."""
    if min_class_count < 0:
        raise ValueError("min_class_count must be non-negative")

    embedding_genes = set(str(gene) for gene in embedding_df.index)
    diagnostics = []
    kept_terms = []

    for term in split_data["terms"]:
        row = {"task_term": term}
        failed_folds = []
        term_splits = split_data["term_splits"][term]

        for fold_name in fold_names:
            if fold_name not in term_splits:
                n_pos = 0
                n_neg = 0
            else:
                fold_df = _coerce_split_df(term_splits[fold_name])
                fold_df = fold_df[fold_df["gene"].isin(embedding_genes)]
                n_pos = int(np.sum(fold_df["result"].to_numpy() == 1))
                n_neg = int(np.sum(fold_df["result"].to_numpy() == 0))

            row[f"{fold_name}_pos"] = n_pos
            row[f"{fold_name}_neg"] = n_neg
            if n_pos < min_class_count or n_neg < min_class_count:
                failed_folds.append(fold_name)

        keep = not failed_folds
        row["min_class_count"] = int(min_class_count)
        row["keep"] = keep
        row["failed_folds"] = ",".join(failed_folds)
        diagnostics.append(row)
        if keep:
            kept_terms.append(term)

    filtered = dict(split_data)
    filtered["terms"] = kept_terms
    filtered["term_splits"] = {
        term: split_data["term_splits"][term] for term in kept_terms
    }
    filtered["stratified_term_splits"] = {
        term: splits
        for term, splits in split_data.get("stratified_term_splits", {}).items()
        if term in kept_terms
    }

    diagnostics_df = pd.DataFrame(diagnostics)
    return filtered, diagnostics_df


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
    if n == 0:
        return metrics
    if not np.all(np.isfinite(y_scores)):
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
        or np.sum(y_true == 1) == 0
        or not np.all(np.isfinite(y_scores))
    ):
        return {
            "precision": np.array([], dtype=float),
            "recall": np.array([], dtype=float),
            "thresholds": np.array([], dtype=float),
            "valid": False,
        }

    precision, recall, thresholds = precision_recall_curve(y_true, y_scores)
    return {
        "precision": precision,
        "recall": recall,
        "thresholds": thresholds,
        "valid": True,
    }


def bootstrap_ci(y_true, y_scores, n_bootstrap=1000, random_state=0, k=10):
    y_true = np.asarray(y_true, dtype=int)
    y_scores = np.asarray(y_scores, dtype=float)
    rng = np.random.RandomState(random_state)
    values = {"AUC": [], "AUPRC": [], "AUPRC_adjusted": [], "PR@10": []}

    if y_true.size == 0 or n_bootstrap <= 0:
        return _empty_ci(values)

    for _ in range(n_bootstrap):
        idx = rng.randint(0, y_true.size, y_true.size)
        sample_metrics = safe_binary_metrics(y_true[idx], y_scores[idx], k=k)
        for metric in values:
            value = sample_metrics[metric]
            if np.isfinite(value):
                values[metric].append(value)

    result = {}
    for metric, metric_values in values.items():
        if metric_values:
            low, high = np.percentile(metric_values, [2.5, 97.5])
            result[metric] = {
                "low": float(low),
                "high": float(high),
                "n_bootstrap": int(len(metric_values)),
            }
        else:
            result[metric] = {"low": np.nan, "high": np.nan, "n_bootstrap": 0}
    return result


def _empty_ci(values):
    return {
        metric: {"low": np.nan, "high": np.nan, "n_bootstrap": 0} for metric in values
    }


def add_ci_columns(record, ci):
    for metric, interval in ci.items():
        record[f"{metric}_CI_low"] = interval["low"]
        record[f"{metric}_CI_high"] = interval["high"]
        record[f"{metric}_CI_n"] = interval["n_bootstrap"]
    return record


def evaluate_study_stratified_predictions(
    split_data,
    predictions_by_term,
    model_name,
    n_bootstrap=1000,
    random_state=42,
    k=10,
    min_class_count=1,
):
    """Evaluate existing holdout predictions across relative study strata."""
    detailed_columns = [
        "model",
        "task_term",
        "study_stratum",
        "split_name",
        "term_included",
        "exclusion_reason",
        "status",
        "AUC",
        "AUC_CI_low",
        "AUC_CI_high",
        "AUC_CI_n",
        "AUPRC",
        "AUPRC_baseline",
        "AUPRC_adjusted",
        "AUPRC_adjusted_CI_low",
        "AUPRC_adjusted_CI_high",
        "AUPRC_adjusted_CI_n",
        "AUPRC_CI_low",
        "AUPRC_CI_high",
        "AUPRC_CI_n",
        "PR@10",
        "PR@10_CI_low",
        "PR@10_CI_high",
        "PR@10_CI_n",
        "n_eval",
        "n_pos",
        "n_neg",
    ]
    stratified_splits = split_data.get("stratified_term_splits", {})
    has_study_splits = any(
        split_name in term_splits
        for term_splits in stratified_splits.values()
        for split_name in STUDY_EVAL_SPLITS
    )
    if not has_study_splits:
        return pd.DataFrame(columns=detailed_columns), pd.DataFrame()

    rows = []
    for term in split_data["terms"]:
        prediction_df = predictions_by_term.get(term)
        if prediction_df is None:
            prediction_df = pd.DataFrame(columns=["gene", "y_true", "y_score"])
        else:
            prediction_df = prediction_df[["gene", "y_true", "y_score"]].copy()
            prediction_df["gene"] = prediction_df["gene"].astype(str)
            prediction_df = prediction_df.drop_duplicates("gene")

        subset_data = {}
        failures = []
        term_strata = stratified_splits.get(term, {})
        for split_name in STUDY_EVAL_SPLITS:
            split_df = _coerce_split_df(term_strata.get(split_name))
            if split_df.empty:
                merged = pd.DataFrame(columns=["gene", "result", "y_true", "y_score"])
            else:
                split_df = split_df.groupby("gene", as_index=False)["result"].max()
                merged = split_df.merge(prediction_df, on="gene", how="inner")
                if not merged.empty and not np.array_equal(
                    merged["result"].to_numpy(dtype=int),
                    merged["y_true"].to_numpy(dtype=int),
                ):
                    raise ValueError(
                        f"Study-stratum labels disagree with holdout labels for term {term}"
                    )

            y_true = merged["result"].to_numpy(dtype=int)
            y_score = merged["y_score"].to_numpy(dtype=float)
            n_pos = int(np.sum(y_true == 1))
            n_neg = int(np.sum(y_true == 0))
            if n_pos < min_class_count or n_neg < min_class_count:
                failures.append(f"{split_name}:pos={n_pos},neg={n_neg}")
            subset_data[split_name] = (y_true, y_score)

        term_included = not failures
        exclusion_reason = ";".join(failures)
        for split_name, (y_true, y_score) in subset_data.items():
            metrics = safe_binary_metrics(y_true, y_score, k=k)
            finite_scores = bool(np.all(np.isfinite(y_score)))
            if not term_included:
                for metric in ("AUC", "AUPRC", "AUPRC_adjusted", "PR@10"):
                    metrics[metric] = np.nan
                status = "excluded_term"
            elif not finite_scores:
                status = "nonfinite_scores"
            else:
                status = "ok"

            ci = bootstrap_ci(
                y_true if status == "ok" else [],
                y_score if status == "ok" else [],
                n_bootstrap=n_bootstrap,
                random_state=stable_seed(
                    random_state, model_name, term, split_name, "study_stratum_ci"
                ),
                k=k,
            )
            record = {
                "model": model_name,
                "task_term": term,
                "study_stratum": split_name.removeprefix("holdout_"),
                "split_name": split_name,
                "term_included": term_included,
                "exclusion_reason": exclusion_reason,
                "status": status,
                **metrics,
            }
            add_ci_columns(record, ci)
            rows.append(record)

    detailed = pd.DataFrame(rows)
    if detailed.empty:
        return pd.DataFrame(columns=detailed_columns), pd.DataFrame()

    summary_rows = []
    n_terms_total = int(detailed["task_term"].nunique())
    for (model, stratum), group in detailed.groupby(
        ["model", "study_stratum"], sort=False
    ):
        included = group[(group["term_included"]) & (group["status"] == "ok")]
        summary_rows.append(
            {
                "model": model,
                "study_stratum": stratum,
                "n_terms_total": n_terms_total,
                "n_terms_included": int(included["task_term"].nunique()),
                "n_term_gene_evaluations": int(included["n_eval"].sum()),
                "n_positive_evaluations": int(included["n_pos"].sum()),
                "n_negative_evaluations": int(included["n_neg"].sum()),
                "AUC_mean": included["AUC"].mean(),
                "AUC_median": included["AUC"].median(),
                "AUPRC_mean": included["AUPRC"].mean(),
                "AUPRC_median": included["AUPRC"].median(),
                "AUPRC_baseline_mean": included["AUPRC_baseline"].mean(),
                "AUPRC_adjusted_mean": included["AUPRC_adjusted"].mean(),
                "AUPRC_adjusted_median": included["AUPRC_adjusted"].median(),
                "PR_at_10_mean": included["PR@10"].mean(),
                "PR_at_10_median": included["PR@10"].median(),
            }
        )
    return detailed.reindex(columns=detailed_columns), pd.DataFrame(summary_rows)


def nanmean(values):
    values = np.asarray(values, dtype=float)
    finite = values[np.isfinite(values)]
    if finite.size == 0:
        return np.nan
    return float(np.mean(finite))


def params_to_key(params):
    return json.dumps(params, sort_keys=True, default=str)


def select_best_record(records, metric_order=("AUC", "AUPRC", "PR@10")):
    if not records:
        return None

    for metric in metric_order:
        finite = [
            record for record in records if np.isfinite(record.get(metric, np.nan))
        ]
        if finite:
            return max(finite, key=lambda record: record[metric])
    return records[0]


def paired_wilcoxon_comparisons(
    model_summaries, metrics=("AUC", "AUPRC", "AUPRC_adjusted", "PR@10")
):
    rows = []
    model_names = list(model_summaries.keys())
    if len(model_names) < 2:
        return pd.DataFrame(
            columns=[
                "metric",
                "model_a",
                "model_b",
                "n_terms",
                "model_a_mean",
                "model_b_mean",
                "median_difference",
                "statistic",
                "pvalue",
            ]
        )

    for metric in metrics:
        ranked = sorted(
            model_names,
            key=lambda name: nanmean(model_summaries[name][metric].values),
            reverse=True,
        )
        for model_a, model_b in itertools.combinations(ranked, 2):
            series_a = model_summaries[model_a][metric]
            series_b = model_summaries[model_b][metric]
            common = series_a.index.intersection(series_b.index)
            vals_a = series_a.loc[common].astype(float)
            vals_b = series_b.loc[common].astype(float)
            valid = np.isfinite(vals_a.values) & np.isfinite(vals_b.values)
            vals_a = vals_a.values[valid]
            vals_b = vals_b.values[valid]

            if vals_a.size >= 2 and not np.allclose(vals_a, vals_b):
                try:
                    statistic, pvalue = wilcoxon(vals_a, vals_b, zero_method="wilcox")
                except ValueError:
                    statistic, pvalue = np.nan, np.nan
            else:
                statistic, pvalue = np.nan, np.nan

            rows.append(
                {
                    "metric": metric,
                    "model_a": model_a,
                    "model_b": model_b,
                    "n_terms": int(vals_a.size),
                    "model_a_mean": nanmean(vals_a),
                    "model_b_mean": nanmean(vals_b),
                    "median_difference": (
                        float(np.median(vals_a - vals_b)) if vals_a.size else np.nan
                    ),
                    "statistic": statistic,
                    "pvalue": pvalue,
                }
            )
    return pd.DataFrame(rows)


def parse_float_list(text):
    return [float(value.strip()) for value in text.split(",") if value.strip()]


def parse_int_list(text):
    return [int(value.strip()) for value in text.split(",") if value.strip()]


def parse_rf_max_features(text):
    values = []
    for raw in text.split(","):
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
