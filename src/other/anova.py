#!/usr/bin/env python3
"""Run a benchmark-family-balanced ANOVA across the primary analyses."""

import argparse
from pathlib import Path

import numpy as np
import pandas as pd
import statsmodels.api as sm
import statsmodels.formula.api as smf
from scipy.stats import chi2_contingency
from statsmodels.stats.multitest import multipletests

RESULTS_ROOT = Path(__file__).resolve().parents[2] / "results" / "tsvs"
ANOVA_ROOT = RESULTS_ROOT / "anova"
INPUT_PATH = ANOVA_ROOT / "anova_input.tsv"

EXPECTED_TASKS = {
    "single_gene": {"go", "omim", "go_temporal"},
    "gene_pair": {"ng", "sl", "tf", "pombe_ng"},
    "gene_set": {"kegg_go", "bto_doid", "go_temporal"},
}
EXPECTED_PAIR_OPERATIONS = {"concat", "product", "sum"}
TASK_ALIASES = {
    "go_generalization_2024_2026_homology": "go_temporal",
    "go_temporal_2024_2026": "go_temporal",
}


def write_tsv(frame: pd.DataFrame, name: str) -> None:
    frame.to_csv(ANOVA_ROOT / name, sep="\t", index=False)


def adjust_pvalues(frame: pd.DataFrame) -> pd.DataFrame:
    frame = frame.copy()
    frame["p_value_bh"] = np.nan
    mask = frame["PR(>F)"].notna()
    if mask.any():
        frame.loc[mask, "p_value_bh"] = multipletests(
            frame.loc[mask, "PR(>F)"], method="fdr_bh"
        )[1]
    return frame


def fit_anova(data: pd.DataFrame, formula: str) -> tuple[pd.DataFrame, object]:
    fit = smf.ols(formula, data=data).fit()
    table = sm.stats.anova_lm(fit, typ=2).reset_index(names="term")
    response = formula.split("~", maxsplit=1)[0].strip()
    corrected_total = ((data[response] - data[response].mean()) ** 2).sum()
    table["percent_corrected_total_variance"] = (
        100 * table["sum_sq"] / corrected_total if corrected_total > 0 else np.nan
    )
    return table, fit


def select_primary_analyses(data: pd.DataFrame) -> pd.DataFrame:
    selected = data[
        data["scope"].eq("intersect")
        & (
            (data["benchmark"].eq("single_gene") & data["analysis"].eq("svm"))
            | (
                data["benchmark"].eq("gene_pair")
                & data["analysis"].str.startswith("svm:", na=False)
            )
            | (
                data["benchmark"].eq("gene_set")
                & data["analysis"].eq("ANDES:no_overlap")
            )
        )
    ].copy()
    selected["operation"] = np.where(
        selected["benchmark"].eq("gene_pair"),
        selected["analysis"].str.split(":").str[-1],
        "not_applicable",
    )
    selected["analysis_id"] = (
        selected["benchmark"].astype(str)
        + ":"
        + selected["task"].astype(str)
        + ":"
        + selected["analysis"].astype(str)
    )

    # Ranks make AUROC and normalized-rank gene-set scores comparable. Higher is better.
    selected["within_analysis_percentile"] = selected.groupby(
        "analysis_id", dropna=False
    )["score"].rank(method="average", pct=True)
    return selected


def validate_coverage(selected: pd.DataFrame) -> pd.DataFrame:
    diagnostics = []
    for benchmark, tasks in EXPECTED_TASKS.items():
        observed = set(selected.loc[selected["benchmark"].eq(benchmark), "task"])
        diagnostics.append(
            {
                "check": f"{benchmark}_tasks",
                "expected": ",".join(sorted(tasks)),
                "observed": ",".join(sorted(observed)),
                "status": "ok" if observed == tasks else "mismatch",
            }
        )
    operations = set(selected.loc[selected["benchmark"].eq("gene_pair"), "operation"])
    diagnostics.append(
        {
            "check": "gene_pair_operations",
            "expected": ",".join(sorted(EXPECTED_PAIR_OPERATIONS)),
            "observed": ",".join(sorted(operations)),
            "status": "ok" if operations == EXPECTED_PAIR_OPERATIONS else "mismatch",
        }
    )
    counts = selected.groupby("analysis_id")["embedding"].nunique()
    diagnostics.append(
        {
            "check": "embedding_count_per_analysis",
            "expected": str(counts.max()),
            "observed": f"min={counts.min()},max={counts.max()}",
            "status": "ok" if counts.min() == counts.max() else "mismatch",
        }
    )
    expected_ids = {
        f"{benchmark}:{task}:{analysis}"
        for benchmark, tasks in EXPECTED_TASKS.items()
        for task in tasks
        for analysis in (
            [f"svm:{operation}" for operation in EXPECTED_PAIR_OPERATIONS]
            if benchmark == "gene_pair"
            else ["svm" if benchmark == "single_gene" else "ANDES:no_overlap"]
        )
    }
    observed_ids = set(selected["analysis_id"])
    diagnostics.append(
        {
            "check": "primary_analyses",
            "expected": len(expected_ids),
            "observed": len(observed_ids),
            "status": "ok" if observed_ids == expected_ids else "mismatch",
        }
    )
    panels = selected.pivot_table(
        index="embedding", columns="analysis_id", values="score"
    )
    diagnostics.append(
        {
            "check": "complete_embedding_panels",
            "expected": "finite score for every analysis",
            "observed": len(panels),
            "status": (
                "ok"
                if not panels.empty and not panels.isna().any(axis=None)
                else "mismatch"
            ),
        }
    )
    return pd.DataFrame(diagnostics)


def make_balanced_scores(
    selected: pd.DataFrame,
) -> tuple[pd.DataFrame, pd.DataFrame, pd.DataFrame]:
    single = selected[selected["benchmark"].eq("single_gene")][
        ["embedding", "benchmark", "task", "within_analysis_percentile"]
    ].copy()
    gene_set = selected[selected["benchmark"].eq("gene_set")][
        ["embedding", "benchmark", "task", "within_analysis_percentile"]
    ].copy()

    # Average the three pair operations before each paired task receives one vote.
    pair = (
        selected[selected["benchmark"].eq("gene_pair")]
        .groupby(["embedding", "benchmark", "task"], as_index=False)
        .agg(
            within_analysis_percentile=("within_analysis_percentile", "mean"),
            n_operations=("operation", "nunique"),
        )
    )
    if not pair["n_operations"].eq(len(EXPECTED_PAIR_OPERATIONS)).all():
        raise ValueError("At least one paired task lacks all three operations")
    pair = pair.drop(columns="n_operations")

    task_scores = pd.concat([single, pair, gene_set], ignore_index=True)
    family_scores = task_scores.groupby(["embedding", "benchmark"], as_index=False).agg(
        family_score=("within_analysis_percentile", "mean"),
        n_tasks=("task", "nunique"),
    )
    wide = family_scores.pivot(
        index="embedding", columns="benchmark", values="family_score"
    ).reset_index()
    expected_columns = sorted(EXPECTED_TASKS)
    missing_columns = set(expected_columns) - set(wide.columns)
    if missing_columns:
        raise ValueError(f"Missing benchmark families: {sorted(missing_columns)}")
    if wide[expected_columns].isna().any(axis=None):
        raise ValueError("At least one embedding is missing a benchmark-family score")
    wide["overall_balanced_score"] = wide[expected_columns].mean(axis=1)
    return task_scores, family_scores, wide


def balanced_anova(data: pd.DataFrame) -> None:
    selected = select_primary_analyses(data)
    diagnostics = validate_coverage(selected)
    if not diagnostics["status"].eq("ok").all():
        write_tsv(diagnostics, "balanced_anova_diagnostics.tsv")
        print("Skipped balanced ANOVA: incomplete task/operation/embedding coverage")
        return

    write_tsv(selected, "balanced_across_task_rank_input.tsv")
    task_scores, family_scores, scores = make_balanced_scores(selected)
    write_tsv(task_scores, "balanced_task_scores.tsv")
    write_tsv(family_scores, "balanced_benchmark_family_scores.tsv")

    meta_columns = [
        "embedding",
        "algorithm_family",
        "modality",
        "dimension",
        "log2_dimension",
    ]
    metadata = selected[meta_columns].drop_duplicates("embedding")
    scores = scores.merge(metadata, on="embedding", how="left")
    scores = scores.sort_values("overall_balanced_score", ascending=False)
    write_tsv(scores, "balanced_embedding_scores.tsv")

    if (
        len(scores) < 8
        or scores["algorithm_family"].nunique() < 2
        or scores["modality"].nunique() < 2
    ):
        diagnostics = pd.concat(
            [
                diagnostics,
                pd.DataFrame(
                    [
                        {
                            "check": "anova_sample",
                            "status": "insufficient_rows_or_attributes",
                            "observed": len(scores),
                        }
                    ]
                ),
            ],
            ignore_index=True,
        )
        write_tsv(diagnostics, "balanced_anova_diagnostics.tsv")
        print("Skipped balanced ANOVA: insufficient embeddings or attribute levels")
        return

    contingency = pd.crosstab(scores["algorithm_family"], scores["modality"])
    chi_squared, association_p, association_df, _ = chi2_contingency(contingency)
    n_observations = contingency.to_numpy().sum()
    cramers_v = np.sqrt(
        (chi_squared / n_observations)
        / min(contingency.shape[0] - 1, contingency.shape[1] - 1)
    )
    write_tsv(
        pd.DataFrame(
            [
                {
                    "variable_1": "algorithm_family",
                    "variable_2": "modality",
                    "n_embeddings": n_observations,
                    "chi_squared": chi_squared,
                    "df": association_df,
                    "p_value": association_p,
                    "cramers_v": cramers_v,
                }
            ]
        ),
        "balanced_attribute_association.tsv",
    )

    fit_data = scores.dropna(
        subset=[
            "overall_balanced_score",
            "algorithm_family",
            "modality",
            "log2_dimension",
        ]
    )
    overall, fit = fit_anova(
        fit_data,
        "overall_balanced_score ~ C(algorithm_family) + C(modality) + log2_dimension",
    )
    overall.insert(0, "response", "overall_balanced_score")
    overall.insert(1, "n_embeddings", len(fit_data))
    overall["r_squared"] = fit.rsquared
    overall["adjusted_r_squared"] = fit.rsquared_adj
    overall = adjust_pvalues(overall)
    write_tsv(overall, "balanced_overall_anova.tsv")

    within_tables = []
    within_diagnostics = []
    for family, family_data in fit_data.groupby("algorithm_family"):
        n_modalities = family_data["modality"].nunique()
        labels = {
            "algorithm_family": family,
            "n_embeddings": len(family_data),
            "n_modalities": n_modalities,
        }
        if len(family_data) <= n_modalities + 1 or n_modalities < 2:
            within_diagnostics.append({**labels, "status": "insufficient_residual_df"})
            continue
        try:
            table, family_fit = fit_anova(
                family_data,
                "overall_balanced_score ~ C(modality) + log2_dimension",
            )
            for column, value in reversed(list(labels.items())):
                table.insert(0, column, value)
            table["r_squared"] = family_fit.rsquared
            table["adjusted_r_squared"] = family_fit.rsquared_adj
            within_tables.append(table)
            within_diagnostics.append({**labels, "status": "ok"})
        except Exception as exc:
            within_diagnostics.append({**labels, "status": "failed", "error": str(exc)})

    within = (
        pd.concat(within_tables, ignore_index=True) if within_tables else pd.DataFrame()
    )
    if not within.empty:
        within = adjust_pvalues(within)
    write_tsv(within, "balanced_within_algorithm_family_anova.tsv")
    diagnostics = pd.concat(
        [diagnostics, pd.DataFrame(within_diagnostics)], ignore_index=True, sort=False
    )
    write_tsv(diagnostics, "balanced_anova_diagnostics.tsv")

    print(f"Analyzed {len(fit_data)} embeddings")
    print("\nBalanced overall ANOVA")
    print(overall.to_string(index=False))
    print("\nWithin-algorithm-family ANOVAs")
    print(within.to_string(index=False))


def task_anovas(data: pd.DataFrame) -> None:
    overall, within, diagnostics = [], [], []
    grouping = ["benchmark", "scope", "task", "analysis"]
    for keys, group in data.groupby(grouping, dropna=False):
        labels = dict(zip(grouping, keys))
        group = group.dropna(
            subset=["score", "algorithm_family", "modality", "log2_dimension"]
        )
        analyses = [
            (
                "overall",
                group,
                "score ~ C(algorithm_family) + C(modality) + log2_dimension",
                labels,
            )
        ]
        analyses.extend(
            (
                "within_family",
                family_data,
                "score ~ C(modality) + log2_dimension",
                {**labels, "algorithm_family": family},
            )
            for family, family_data in group.groupby("algorithm_family")
        )
        for kind, fit_data, formula, fit_labels in analyses:
            status = {
                **fit_labels,
                "analysis_type": kind,
                "n_embeddings": len(fit_data),
            }
            if len(fit_data) < (8 if kind == "overall" else 5) or (
                kind == "within_family" and fit_data["modality"].nunique() < 2
            ):
                diagnostics.append(
                    {**status, "status": "insufficient_rows_or_modalities"}
                )
                continue
            try:
                table, fit = fit_anova(fit_data, formula)
                if fit.df_resid <= 0:
                    raise ValueError("No residual degrees of freedom")
                for name, value in fit_labels.items():
                    table[name] = value
                table["n_embeddings"] = len(fit_data)
                (overall if kind == "overall" else within).append(adjust_pvalues(table))
                diagnostics.append(
                    {
                        **status,
                        "status": "ok",
                        "r_squared": fit.rsquared,
                        "adjusted_r_squared": fit.rsquared_adj,
                    }
                )
            except (ValueError, np.linalg.LinAlgError) as exc:
                diagnostics.append({**status, "status": "failed", "error": str(exc)})
    columns = ["term", "sum_sq", "df", "F", "PR(>F)", "p_value_bh"]
    write_tsv(
        (
            pd.concat(overall, ignore_index=True)
            if overall
            else pd.DataFrame(columns=columns)
        ),
        "overall_modality_algorithm_anova.tsv",
    )
    write_tsv(
        (
            pd.concat(within, ignore_index=True)
            if within
            else pd.DataFrame(columns=columns)
        ),
        "within_algorithm_family_anova.tsv",
    )
    write_tsv(pd.DataFrame(diagnostics), "anova_diagnostics.tsv")


def run(data: pd.DataFrame, out_root: Path = ANOVA_ROOT) -> None:
    global ANOVA_ROOT
    ANOVA_ROOT = out_root
    ANOVA_ROOT.mkdir(parents=True, exist_ok=True)
    data = data[~data["embedding"].str.contains("+", regex=False, na=False)].copy()
    data["task"] = data["task"].replace(TASK_ALIASES)
    task_anovas(data)
    balanced_anova(data)


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input", type=Path, default=INPUT_PATH)
    parser.add_argument("--out-root", type=Path, default=ANOVA_ROOT)
    args = parser.parse_args()
    run(pd.read_csv(args.input, sep="\t"), args.out_root)


if __name__ == "__main__":
    main()
