#!/usr/bin/env python3
"""Summarize saved benchmark metrics; raw predictions are never modified."""

from __future__ import annotations

import argparse
import ast
from itertools import combinations
import json
import os
from pathlib import Path
import pickle
import signal
import warnings

import numpy as np
import pandas as pd
from scipy import stats

from paired_bootstrap import bh, bootstrap_context, comparison_family

REPO_ROOT = Path(__file__).resolve().parents[2]
CONTEXT = ["benchmark", "task", "scope", "classifier", "operation", "method", "mode"]
GROUP = CONTEXT + ["metric"]
SINGLE_METRICS = {
    "AUC": "AUROC",
    "AUPRC": "AUPRC",
    "AUPRC_baseline": "prior",
    "AUPRC_adjusted_log2": "adjusted_AUPRC",
    "PR@10": "PR@10",
}
PAIR_METRICS = {f"outer_{key}": value for key, value in SINGLE_METRICS.items()}
TASKS = {"kegg_go", "bto_doid", "go_temporal"}


def write_tsv(frame: pd.DataFrame, path: Path) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    frame.to_csv(path, sep="\t", index=False)


def result_files(root: Path) -> list[Path]:
    def expired(signum, frame):
        raise TimeoutError(f"Result discovery exceeded 120 seconds: {root}")

    previous = signal.signal(signal.SIGALRM, expired)
    signal.alarm(120)
    paths = []
    try:
        for directory, dirs, files in os.walk(root, followlinks=False):
            relative = Path(directory).relative_to(root)
            if len(relative.parts) >= 6:
                dirs[:] = []
            for name in files:
                path = Path(directory) / name
                if name.endswith((".csv", "_results.pkl")) and not path.is_symlink():
                    paths.append(path)
    finally:
        signal.alarm(0)
        signal.signal(signal.SIGALRM, previous)
    return sorted(paths)


def metadata(path: Path) -> pd.DataFrame:
    frame = pd.read_csv(path).rename(columns={"Embeding": "embedding"})
    if frame["embedding"].duplicated().any():
        raise ValueError("Repeated embedding names in metadata")

    def dimension(value):
        try:
            shape = ast.literal_eval(str(value))
            return float(shape[-1] if isinstance(shape, (tuple, list)) else shape)
        except (ValueError, SyntaxError, TypeError):
            return np.nan

    frame["algorithm_family"] = frame["Method"]
    frame["modality"] = frame["Category"]
    frame["dimension"] = frame["Original Dimensions"].map(dimension)
    frame["log2_dimension"] = np.log2(frame["dimension"].where(frame["dimension"] > 0))
    return frame


def add_adjusted(frame: pd.DataFrame, prefix: str = "") -> pd.DataFrame:
    frame = frame.copy()
    ap = pd.to_numeric(frame[f"{prefix}AUPRC"], errors="coerce")
    prior = pd.to_numeric(frame[f"{prefix}AUPRC_baseline"], errors="coerce")
    frame[f"{prefix}AUPRC_adjusted_log2"] = np.log2(
        ap.where(ap > 0) / prior.where(prior > 0)
    )
    return frame


def long_metrics(frame: pd.DataFrame, context: dict, metrics: dict) -> pd.DataFrame:
    frame = frame.copy()
    for key, value in context.items():
        frame[key] = value
    for column in CONTEXT:
        if column not in frame:
            frame[column] = ""
    counts = [column for column in frame if column.startswith("n_")]
    identifiers = CONTEXT + ["embedding", "unit", "unit_type"]
    identifiers += [
        column
        for column in ("task_term", "term1", "term2", "fold", "status", "source_file")
        if column in frame
    ]
    identifiers += counts
    present = [column for column in metrics if column in frame]
    result = frame.melt(
        id_vars=identifiers, value_vars=present, var_name="metric", value_name="score"
    )
    result["metric"] = result["metric"].map(metrics)
    result["score"] = pd.to_numeric(result["score"], errors="coerce").replace(
        [np.inf, -np.inf], np.nan
    )
    return result


def single_training_time(saved: dict, context: dict) -> list[dict]:
    rows = []
    models = saved.get("models", {"multilabel_mlp": saved})
    for classifier, payload in models.items():
        holdout = payload.get("holdout_summary", {})
        holdout = pd.DataFrame([holdout]) if isinstance(holdout, dict) else holdout
        if holdout.empty:
            continue
        if "training_time_seconds" in holdout:
            training = holdout["training_time_seconds"].sum(min_count=1)
        else:
            if not {"holdout_time", "holdout_eval_time"}.issubset(holdout):
                warnings.warn(f"Training timing unavailable: {context}, {classifier}")
                continue
            training = (
                (holdout["holdout_time"] - holdout["holdout_eval_time"])
                .clip(lower=0)
                .sum(min_count=1)
            )
        rows.append({**context, "model": classifier, "training_time_seconds": training})
    return rows


def collect(raw_root: Path) -> tuple[pd.DataFrame, dict[str, pd.DataFrame], dict]:
    details, single_times, pair_times, set_times = [], [], [], []
    pair_contexts = {}
    for path in result_files(raw_root):
        parts = path.relative_to(raw_root).parts
        benchmark = parts[0]
        if benchmark == "single_gene" and len(parts) == 6:
            _, task, scope, embedding, classifier, _ = parts
            context = dict(
                benchmark=benchmark,
                task=task,
                scope=scope,
                embedding=embedding,
                classifier=classifier,
            )
            if path.name.endswith(
                ("_gene_level_holdout_summary.csv", "_multilabel_mlp_holdout_terms.csv")
            ):
                frame = add_adjusted(pd.read_csv(path))
                frame["unit"], frame["unit_type"] = (
                    frame["task_term"].astype(str),
                    "term",
                )
                details.append(
                    long_metrics(
                        frame,
                        {**context, "source_file": str(path.relative_to(raw_root))},
                        SINGLE_METRICS,
                    )
                )
            elif path.name.endswith("_multilabel_mlp_summary.csv"):
                frame = pd.read_csv(path)
                if {"micro_AUPRC", "micro_AUPRC_baseline"}.issubset(frame):
                    frame = add_adjusted(frame, "micro_")
                    frame["unit"], frame["unit_type"] = "micro", "aggregate"
                    metrics = {
                        f"micro_{key}": f"micro_{value}"
                        for key, value in SINGLE_METRICS.items()
                    }
                    details.append(
                        long_metrics(
                            frame,
                            {**context, "source_file": str(path.relative_to(raw_root))},
                            metrics,
                        )
                    )
            elif path.name.endswith("_results.pkl"):
                with path.open("rb") as handle:
                    saved = pickle.load(handle)
                single_times.extend(
                    single_training_time(
                        saved,
                        {key: context[key] for key in ("task", "scope", "embedding")},
                    )
                )
        elif (
            benchmark == "gene_pair"
            and len(parts) == 6
            and path.name.endswith("_results.pkl")
        ):
            _, task, scope, embedding, operation, _ = parts
            context = dict(
                benchmark=benchmark,
                task=task,
                scope=scope,
                embedding=embedding,
                operation=operation,
            )
            with path.open("rb") as handle:
                saved = pickle.load(handle)
            frame = saved.get("fold_results")
            if frame is None:
                frame = pd.DataFrame(
                    [
                        row
                        for payload in saved["model_payloads"].values()
                        for row in payload["rows"]
                    ]
                )
            frame = add_adjusted(frame, "outer_")
            frame["classifier"] = frame["model"].replace({"multilabel_mlp": "mlp"})
            frame["unit"], frame["unit_type"] = frame["fold"].astype(str), "fold"
            details.append(
                long_metrics(
                    frame,
                    {**context, "source_file": str(path.relative_to(raw_root))},
                    PAIR_METRICS,
                )
            )
            timing = frame.groupby("model", as_index=False)["inner_time"].sum()
            for row in timing.to_dict("records"):
                pair_times.append({**context, **row})
            pair_contexts.setdefault((task, scope, operation), set()).add(embedding)
        elif benchmark == "gene_set" and path.name.endswith(
            ("_matched_pair_ranks.csv", "_term_auroc.csv", "_summary.csv")
        ):
            directories = parts[1:-1]
            if not directories:
                continue
            if directories[0] in TASKS:
                task, scope, embedding = directories[:3]
                method = next(
                    (
                        value
                        for value in directories[3:]
                        if value in {"ANDES", "cos_sim"}
                    ),
                    "ANDES",
                )
                mode = next(
                    (
                        value
                        for value in directories[3:]
                        if value in {"overlap", "no_overlap"}
                    ),
                    "no_overlap",
                )
            elif len(directories) == 5:
                method, mode, scope, task, embedding = directories
            else:
                continue
            context = dict(
                benchmark=benchmark,
                task=task,
                scope=scope,
                embedding=embedding,
                method=method,
                mode=mode,
            )
            frame = pd.read_csv(path)
            if path.name.endswith("_summary.csv"):
                for row in frame.to_dict("records"):
                    set_times.append(
                        {
                            **context,
                            "embedding_scope": scope,
                            "runtime_seconds": row.get("runtime_seconds", np.nan),
                        }
                    )
                continue
            if path.name.endswith("_matched_pair_ranks.csv"):
                below = frame["status"].eq("below_distinct_min_size")
                frame.loc[below, "normalized_rank_score"] = 0.0
                frame["unit"] = [
                    json.dumps(pair, separators=(",", ":"))
                    for pair in zip(
                        frame["term1"].astype(str), frame["term2"].astype(str)
                    )
                ]
                frame["unit_type"] = "matched_pair"
                metrics = {
                    value: value
                    for value in ("rank", "reciprocal_rank", "normalized_rank_score")
                }
            else:
                frame["unit"], frame["unit_type"] = frame["term1"].astype(str), "term"
                metrics = {"AUROC": "AUROC"}
            details.append(
                long_metrics(
                    frame,
                    {**context, "source_file": str(path.relative_to(raw_root))},
                    metrics,
                )
            )
    if not details:
        raise ValueError(f"No supported result bundles found under {raw_root}")
    frame = pd.concat(details, ignore_index=True, sort=False)
    frame[CONTEXT] = frame[CONTEXT].fillna("")
    duplicated = frame.duplicated(CONTEXT + ["embedding", "metric", "unit"])
    if duplicated.any():
        raise ValueError(
            f"Duplicate metric units, e.g. {frame.loc[duplicated, 'source_file'].iloc[0]}"
        )
    timing = {
        "single_gene": pd.DataFrame(single_times),
        "gene_pair": pd.DataFrame(pair_times),
        "gene_set": pd.DataFrame(set_times),
    }
    return frame, timing, pair_contexts


def summarize(
    details: pd.DataFrame,
    raw_root: Path,
    contexts: dict,
    n_bootstrap: int,
    paired: bool,
) -> tuple[pd.DataFrame, pd.DataFrame]:
    summary = details.groupby(GROUP + ["embedding"], as_index=False).agg(
        mean=("score", "mean"),
        std=("score", "std"),
        n_units=("score", "count"),
    )
    margin = (
        stats.t.ppf(0.975, summary["n_units"] - 1)
        * summary["std"]
        / np.sqrt(summary["n_units"])
    )
    summary["CI95_low"], summary["CI95_high"] = (
        summary["mean"] - margin,
        summary["mean"] + margin,
    )
    summary["ci_method"] = "Student t across terms"
    summary.loc[summary["n_units"].lt(2), "ci_method"] = (
        "unavailable: fewer than two terms"
    )
    pair_mask = summary["benchmark"].eq("gene_pair")
    summary.loc[pair_mask, ["CI95_low", "CI95_high"]] = np.nan
    summary.loc[pair_mask, "ci_method"] = "unavailable: incomplete outer predictions"
    intervals, comparisons = [], []
    for (task, scope, operation), embeddings in sorted(contexts.items()):
        boot, compared = bootstrap_context(
            raw_root / "gene_pair",
            task,
            scope,
            operation,
            sorted(embeddings),
            n_bootstrap,
            paired,
        )
        for row in boot.to_dict("records"):
            for metric in ("AUROC", "adjusted_AUPRC", "AUPRC", "PR@10"):
                intervals.append(
                    {
                        "benchmark": "gene_pair",
                        "task": task,
                        "scope": scope,
                        "operation": operation,
                        "classifier": row["classifier"],
                        "embedding": row["embedding"],
                        "metric": metric,
                        "bootstrap_low": row[f"{metric}_CI95_low"],
                        "bootstrap_high": row[f"{metric}_CI95_high"],
                        "bootstrap_replicates": n_bootstrap,
                    }
                )
        if not compared.empty:
            comparisons.append(compared)
    if intervals:
        summary = summary.merge(
            pd.DataFrame(intervals),
            how="left",
            on=[
                "benchmark",
                "task",
                "scope",
                "operation",
                "classifier",
                "embedding",
                "metric",
            ],
            validate="one_to_one",
        )
        available = summary["bootstrap_low"].notna()
        summary.loc[available, "CI95_low"] = summary.loc[available, "bootstrap_low"]
        summary.loc[available, "CI95_high"] = summary.loc[available, "bootstrap_high"]
        summary.loc[available, "ci_method"] = (
            "class-stratified observations within fold; mean of three folds"
        )
        summary = summary.drop(columns=["bootstrap_low", "bootstrap_high"])
    prior = (
        summary["benchmark"].eq("gene_pair")
        & summary["metric"].eq("prior")
        & summary["n_units"].eq(3)
    )
    summary.loc[prior, "CI95_low"] = summary.loc[prior, "mean"]
    summary.loc[prior, "CI95_high"] = summary.loc[prior, "mean"]
    summary.loc[prior, "ci_method"] = "fixed class counts in stratified resamples"
    summary["rank"] = summary.groupby(GROUP)["mean"].rank(
        ascending=False, method="average"
    )
    ranks = summary["metric"].eq("rank")
    summary.loc[ranks, "rank"] = (
        summary.loc[ranks].groupby(GROUP)["mean"].rank(ascending=True, method="average")
    )
    return summary, (
        pd.concat(comparisons, ignore_index=True) if comparisons else pd.DataFrame()
    )


def paired_wilcoxon(details: pd.DataFrame, meta: pd.DataFrame) -> pd.DataFrame:
    observations = details[
        ~details["benchmark"].eq("gene_pair") & ~details["unit_type"].eq("aggregate")
    ].dropna(subset=["score"])
    rows = []
    for keys, group in observations.groupby(GROUP):
        labels = dict(zip(GROUP, keys))
        matrices = {
            "embedding": group.pivot(index="unit", columns="embedding", values="score")
        }
        base = group[~group["embedding"].str.contains("+", regex=False)].merge(
            meta[["embedding", "modality"]], on="embedding", validate="many_to_one"
        )
        matrices["modality"] = base.pivot_table(
            index="unit", columns="modality", values="score", aggfunc="mean"
        )
        for kind, matrix in matrices.items():
            for first, second in combinations(sorted(matrix.columns), 2):
                family = (
                    comparison_family(first, second)
                    if kind == "embedding"
                    else "modality"
                )
                if family is None:
                    continue
                matched = matrix[[first, second]].dropna()
                difference = matched[first] - matched[second]
                if len(difference) < 2:
                    statistic, p_value, status = (
                        np.nan,
                        np.nan,
                        "insufficient shared terms",
                    )
                elif difference.eq(0).all():
                    statistic, p_value, status = 0.0, 1.0, "all differences zero"
                else:
                    statistic, p_value = stats.wilcoxon(
                        difference, alternative="two-sided", zero_method="wilcox"
                    )
                    status = "ok"
                rows.append(
                    {
                        **labels,
                        "comparison_type": kind,
                        "comparison_family": family,
                        "name_1": first,
                        "name_2": second,
                        "n_paired_units": len(matched),
                        "mean_1": matched[first].mean(),
                        "mean_2": matched[second].mean(),
                        "mean_difference": difference.mean(),
                        "median_difference": difference.median(),
                        "wilcoxon_statistic": statistic,
                        "p_value": p_value,
                        "status": status,
                        "test": "two-sided paired Wilcoxon across shared terms",
                    }
                )
    result = pd.DataFrame(rows)
    if result.empty:
        return pd.DataFrame(
            columns=GROUP
            + [
                "comparison_type",
                "comparison_family",
                "name_1",
                "name_2",
                "n_paired_units",
                "mean_1",
                "mean_2",
                "mean_difference",
                "median_difference",
                "wilcoxon_statistic",
                "p_value",
                "p_value_bh",
                "status",
                "test",
            ]
        )
    result["p_value_bh"] = result.groupby(
        GROUP + ["comparison_type", "comparison_family"]
    )["p_value"].transform(bh)
    return result


def anova_input(summary: pd.DataFrame, meta: pd.DataFrame) -> pd.DataFrame:
    selected = summary[
        (~summary["benchmark"].eq("gene_set") & summary["metric"].eq("AUROC"))
        | (
            summary["benchmark"].eq("gene_set")
            & (
                (summary["task"].eq("bto_doid") & summary["metric"].eq("AUROC"))
                | (
                    ~summary["task"].eq("bto_doid")
                    & summary["metric"].eq("normalized_rank_score")
                )
            )
        )
    ].copy()
    selected = selected[~selected["embedding"].str.contains("+", regex=False)]
    selected["analysis"] = selected["classifier"]
    pair = selected["benchmark"].eq("gene_pair")
    selected.loc[pair, "analysis"] = (
        selected.loc[pair, "classifier"] + ":" + selected.loc[pair, "operation"]
    )
    gene_set = selected["benchmark"].eq("gene_set")
    selected.loc[gene_set, "analysis"] = (
        selected.loc[gene_set, "method"] + ":" + selected.loc[gene_set, "mode"]
    )
    columns = ["score", "embedding", "benchmark", "task", "scope", "analysis"]
    return selected.rename(columns={"mean": "score"})[columns].merge(
        meta[
            ["embedding", "algorithm_family", "modality", "dimension", "log2_dimension"]
        ],
        on="embedding",
        how="left",
        validate="many_to_one",
    )


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--raw-root", type=Path, default=REPO_ROOT / "results/raw")
    parser.add_argument("--out-root", type=Path, default=REPO_ROOT / "results/tsvs")
    parser.add_argument(
        "--metadata", type=Path, default=REPO_ROOT / "data/embed_meta.csv"
    )
    parser.add_argument("--n-bootstrap", type=int, default=1000)
    parser.add_argument(
        "--paired-comparisons",
        action="store_true",
        help="Also bootstrap paired AUROC/adjusted-AUPRC differences (expensive).",
    )
    parser.add_argument(
        "--skip-anova",
        action="store_true",
        help="Export ANOVA input without fitting models.",
    )
    args = parser.parse_args()
    if args.n_bootstrap < 2:
        parser.error("--n-bootstrap must be at least 2")
    meta = metadata(args.metadata)
    details, timing, contexts = collect(args.raw_root)
    missing = set(details["embedding"]) - set(meta["embedding"])
    if missing:
        raise ValueError(f"Missing embedding metadata: {sorted(missing)}")
    summary, bootstrap = summarize(
        details, args.raw_root, contexts, args.n_bootstrap, args.paired_comparisons
    )
    write_tsv(details, args.out_root / "metrics_long.tsv")
    write_tsv(summary, args.out_root / "embedding_summary.tsv")
    write_tsv(paired_wilcoxon(details, meta), args.out_root / "paired_wilcoxon.tsv")
    if not bootstrap.empty:
        write_tsv(bootstrap, args.out_root / "paired_bootstrap.tsv")
    for benchmark, frame in timing.items():
        if not frame.empty:
            write_tsv(frame, args.out_root / "timing" / f"{benchmark}_timing.tsv")
    meta.rename(columns={"embedding": "Embeding"})[
        ["Embeding", "Method", "Category", "Original Dimensions"]
    ].to_csv(args.out_root / "embed_meta.csv", index=False)
    data = anova_input(summary, meta)
    write_tsv(data, args.out_root / "anova/anova_input.tsv")
    if args.skip_anova:
        print("Skipped ANOVA: --skip-anova requested")
    else:
        complete = data.replace([np.inf, -np.inf], np.nan).dropna(
            subset=["score", "algorithm_family", "modality", "log2_dimension"]
        )
        eligible = complete.groupby(["benchmark", "scope", "task", "analysis"]).filter(
            lambda group: group["embedding"].nunique() >= 8
            and group["algorithm_family"].nunique() > 1
            and group["modality"].nunique() > 1
            and group["log2_dimension"].nunique() > 1
            and len(group)
            > group["algorithm_family"].nunique() + group["modality"].nunique()
        )
        if eligible.empty:
            print("Skipped ANOVA: insufficient complete embeddings or attribute levels")
        else:
            if len(eligible) < len(data):
                print("ANOVA: skipped incomplete or underpowered analysis groups")
            import anova

            anova.run(eligible, args.out_root / "anova")
    print(
        f"Wrote {len(details)} metric rows and {len(summary)} embedding summaries to {args.out_root}"
    )


if __name__ == "__main__":
    main()
