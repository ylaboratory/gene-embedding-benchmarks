#!/usr/bin/env python3
"""Reproduce the paper's pooled gene-pair operation/algorithm ANOVA.

The analysis uses mean outer-fold AUROC from the intersected-gene SVM runs,
the three human pair tasks, and the 42 individual (non-concatenated) embeddings.
"""

from __future__ import annotations

import argparse
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats

REPO_ROOT = Path(__file__).resolve().parents[2]
REVISION_ROOT = REPO_ROOT / "results" / "tsvs"
OUTPUT_ROOT = REVISION_ROOT / "anova"
INPUT_PATH = OUTPUT_ROOT / "anova_input.tsv"

TASKS = ["NG", "SL", "TF"]
OPERATIONS = ["concat", "sum", "product"]
ALGORITHM_FAMILIES = [
    "non-ML",
    "matrix factorization",
    "MLP",
    "RNN",
    "skip-gram/CBOW",
    "Transformer",
]


def load_input(data: pd.DataFrame) -> pd.DataFrame:
    results = data[
        data["benchmark"].eq("gene_pair")
        & data["scope"].eq("intersect")
        & data["task"].isin([task.lower() for task in TASKS])
        & data["analysis"].isin([f"svm:{operation}" for operation in OPERATIONS])
    ].copy()
    results["task"] = results["task"].str.upper()
    results["operation"] = results["analysis"].str.split(":").str[-1]
    results = results.rename(columns={"score": "outer_AUC"})
    # The manuscript's operation analysis compares individual embeddings only.
    results = results[~results["embedding"].str.contains("+", regex=False)].copy()
    if results["algorithm_family"].isna().any():
        missing = sorted(
            results.loc[results["algorithm_family"].isna(), "embedding"].unique()
        )
        raise ValueError(f"Missing metadata for embeddings: {missing}")
    if results["embedding"].nunique() != 42:
        raise ValueError(
            f"Expected 42 individual embeddings; found {results['embedding'].nunique()}"
        )
    if (
        results.duplicated(["task", "operation", "embedding"]).any()
        or not results.groupby("embedding")
        .size()
        .eq(len(TASKS) * len(OPERATIONS))
        .all()
    ):
        raise ValueError(
            "Each embedding must have all three human tasks and operations exactly once"
        )
    if not set(results["algorithm_family"]).issubset(ALGORITHM_FAMILIES):
        raise ValueError("Unrecognized algorithm family in operation analysis")
    if not np.isfinite(results["outer_AUC"]).all():
        raise ValueError("Missing/nonfinite operation-analysis scores")
    return results[
        ["embedding", "task", "operation", "algorithm_family", "modality", "outer_AUC"]
    ].sort_values(["task", "operation", "algorithm_family", "embedding"])


def dummy(level: str, levels: list[str]) -> np.ndarray:
    return np.asarray([float(level == candidate) for candidate in levels[1:]])


def design_blocks(task: str, operation: str, algorithm: str) -> dict[str, np.ndarray]:
    task_values = dummy(task, TASKS)
    operation_values = dummy(operation, OPERATIONS)
    algorithm_values = dummy(algorithm, ALGORITHM_FAMILIES)
    return {
        "Intercept": np.ones(1),
        "task": task_values,
        "operation": operation_values,
        "algorithm_family": algorithm_values,
        "task:operation": np.outer(task_values, operation_values).ravel(),
        "task:algorithm_family": np.outer(task_values, algorithm_values).ravel(),
        "operation:algorithm_family": np.outer(
            operation_values, algorithm_values
        ).ravel(),
        "task:operation:algorithm_family": (
            task_values[:, None, None]
            * operation_values[None, :, None]
            * algorithm_values[None, None, :]
        ).ravel(),
    }


def build_design(frame: pd.DataFrame) -> tuple[np.ndarray, dict[str, slice]]:
    rows = []
    term_slices: dict[str, slice] = {}
    for row in frame.itertuples(index=False):
        blocks = design_blocks(row.task, row.operation, row.algorithm_family)
        rows.append(np.concatenate(list(blocks.values())))
        if not term_slices:
            start = 0
            for term, values in blocks.items():
                term_slices[term] = slice(start, start + len(values))
                start += len(values)
    return np.vstack(rows), term_slices


def residual_sum_squares(x: np.ndarray, y: np.ndarray) -> tuple[float, int]:
    beta = np.linalg.lstsq(x, y, rcond=None)[0]
    residual = y - x @ beta
    return float(residual @ residual), int(np.linalg.matrix_rank(x))


def factorial_anova(
    frame: pd.DataFrame, x: np.ndarray, term_slices: dict[str, slice]
) -> tuple[pd.DataFrame, np.ndarray, np.ndarray, float, int]:
    y = frame["outer_AUC"].to_numpy(dtype=float)
    terms = [term for term in term_slices if term != "Intercept"]
    included = [0]
    previous_sse, previous_rank = residual_sum_squares(x[:, included], y)
    rows = []

    full_sse, full_rank = residual_sum_squares(x, y)
    residual_df = len(y) - full_rank
    residual_ms = full_sse / residual_df

    for term in terms:
        block = term_slices[term]
        included.extend(range(block.start, block.stop))
        current_sse, current_rank = residual_sum_squares(x[:, included], y)
        term_ss = previous_sse - current_sse
        term_df = current_rank - previous_rank
        mean_sq = term_ss / term_df
        f_value = mean_sq / residual_ms
        rows.append(
            {
                "term": term,
                "sum_sq": term_ss,
                "df": term_df,
                "mean_sq": mean_sq,
                "F": f_value,
                "p_value": stats.f.sf(f_value, term_df, residual_df),
            }
        )
        previous_sse, previous_rank = current_sse, current_rank

    rows.append(
        {
            "term": "Residual",
            "sum_sq": full_sse,
            "df": residual_df,
            "mean_sq": residual_ms,
            "F": np.nan,
            "p_value": np.nan,
        }
    )

    beta = np.linalg.lstsq(x, y, rcond=None)[0]
    covariance = residual_ms * np.linalg.pinv(x.T @ x)
    return pd.DataFrame(rows), beta, covariance, residual_ms, residual_df


def design_row(task: str, operation: str, algorithm: str) -> np.ndarray:
    return np.concatenate(list(design_blocks(task, operation, algorithm).values()))


def marginal_vector(operation: str, algorithm: str | None = None) -> np.ndarray:
    algorithms = ALGORITHM_FAMILIES if algorithm is None else [algorithm]
    rows = [
        design_row(task, operation, family) for task in TASKS for family in algorithms
    ]
    return np.mean(rows, axis=0)


def estimated_marginal_means(
    beta: np.ndarray, covariance: np.ndarray, residual_df: int
) -> tuple[pd.DataFrame, pd.DataFrame]:
    mean_rows = []
    contrast_rows = []
    scopes: list[tuple[str, str | None]] = [("overall", None)] + [
        ("within_algorithm_family", family) for family in ALGORITHM_FAMILIES
    ]
    comparisons = [("product", "concat"), ("product", "sum"), ("concat", "sum")]

    for scope, algorithm in scopes:
        vectors = {
            operation: marginal_vector(operation, algorithm) for operation in OPERATIONS
        }
        for operation, vector in vectors.items():
            estimate = float(vector @ beta)
            standard_error = float(np.sqrt(vector @ covariance @ vector))
            mean_rows.append(
                {
                    "scope": scope,
                    "algorithm_family": algorithm or "all",
                    "operation": operation,
                    "emmean_AUROC": estimate,
                    "standard_error": standard_error,
                    "df": residual_df,
                }
            )

        for operation_a, operation_b in comparisons:
            contrast = vectors[operation_a] - vectors[operation_b]
            estimate = float(contrast @ beta)
            standard_error = float(np.sqrt(contrast @ covariance @ contrast))
            t_value = estimate / standard_error
            raw_p = float(2 * stats.t.sf(abs(t_value), residual_df))
            tukey_p = float(
                stats.studentized_range.sf(
                    np.sqrt(2) * abs(t_value), len(OPERATIONS), residual_df
                )
            )
            contrast_rows.append(
                {
                    "scope": scope,
                    "algorithm_family": algorithm or "all",
                    "operation_a": operation_a,
                    "operation_b": operation_b,
                    "difference_AUROC": estimate,
                    "standard_error": standard_error,
                    "t_value": t_value,
                    "df": residual_df,
                    "p_value": raw_p,
                    "p_adjusted_tukey": tukey_p,
                }
            )
    return pd.DataFrame(mean_rows), pd.DataFrame(contrast_rows)


def run(data: pd.DataFrame, out_root: Path = OUTPUT_ROOT) -> None:
    out_root.mkdir(parents=True, exist_ok=True)
    frame = load_input(data)
    x, term_slices = build_design(frame)
    anova, beta, covariance, _, residual_df = factorial_anova(frame, x, term_slices)
    emmeans, contrasts = estimated_marginal_means(beta, covariance, residual_df)

    frame.to_csv(
        out_root / "gene_pair_operation_anova_input.tsv", sep="\t", index=False
    )
    anova.to_csv(
        out_root / "gene_pair_operation_factorial_anova.tsv",
        sep="\t",
        index=False,
    )
    emmeans.to_csv(out_root / "gene_pair_operation_emmeans.tsv", sep="\t", index=False)
    contrasts.to_csv(
        out_root / "gene_pair_operation_emm_contrasts.tsv",
        sep="\t",
        index=False,
    )

    print(
        f"Wrote pooled operation analysis for {frame['embedding'].nunique()} embeddings"
    )
    print(anova.to_string(index=False))
    print("\nOverall operation contrasts:")
    print(contrasts[contrasts["scope"].eq("overall")].to_string(index=False))


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input", type=Path, default=INPUT_PATH)
    parser.add_argument("--out-root", type=Path, default=OUTPUT_ROOT)
    args = parser.parse_args()
    run(pd.read_csv(args.input, sep="\t"), args.out_root)


if __name__ == "__main__":
    main()
