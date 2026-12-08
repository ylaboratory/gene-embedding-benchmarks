"""Observation-level bootstrap summaries from saved paired-gene predictions."""

from __future__ import annotations

import argparse
import hashlib
from itertools import combinations
import pickle
from pathlib import Path
import warnings

import numpy as np
import pandas as pd

REPO_ROOT = Path(__file__).resolve().parents[2]
FUSION_CHAINS = [
    "GENEPT-MODEL3+NODE2VEC",
    "NODE2VEC+T5+EVO2+GENEPT-MODEL3+FROGS-ARCHS4+SCGPT-HUMAN+MUT2VEC",
    "NODE2VEC+T5+EVO2+FROGS-ARCHS4+SCGPT-HUMAN+MUT2VEC",
]
FUSIONS = {f"{chain}__{mode}" for chain in FUSION_CHAINS for mode in ("RAW", "L2")}
COMPONENTS = set(FUSION_CHAINS[1].split("+"))


def comparison_family(name_1: str, name_2: str) -> str | None:
    if "+" not in name_1 and "+" not in name_2:
        return "nonfusion"
    if {name_1, name_2}.issubset(FUSIONS | COMPONENTS) and (
        name_1 in FUSIONS or name_2 in FUSIONS
    ):
        return "fusion"
    return None


try:
    from numba import njit
except ImportError:
    njit = None


def _metrics_loop(
    weights: np.ndarray,
    order: np.ndarray,
    starts: np.ndarray,
    labels: np.ndarray,
    k: int,
) -> np.ndarray:
    result = np.empty((len(weights), 4))
    for row in range(len(weights)):
        cumulative_positive, cumulative_negative = 0.0, 0.0
        auc_numerator, ap_numerator = 0.0, 0.0
        top_positive, top_count = 0.0, 0.0
        for group in range(len(starts)):
            stop = starts[group + 1] if group + 1 < len(starts) else len(order)
            positive, negative = 0.0, 0.0
            for index in range(starts[group], stop):
                weight = weights[row, order[index]]
                positive += weight * labels[index]
                negative += weight * (1 - labels[index])
                retained = min(weight, max(0.0, k - top_count))
                top_positive += retained * labels[index]
                top_count += retained
            auc_numerator += negative * (cumulative_positive + 0.5 * positive)
            cumulative_positive += positive
            cumulative_negative += negative
            total = cumulative_positive + cumulative_negative
            if total > 0:
                ap_numerator += positive * cumulative_positive / total
        result[row, 0] = auc_numerator / (cumulative_positive * cumulative_negative)
        prior = cumulative_positive / (cumulative_positive + cumulative_negative)
        result[row, 1] = np.log2(ap_numerator / cumulative_positive / prior)
        result[row, 2] = ap_numerator / cumulative_positive
        result[row, 3] = top_positive / top_count
    return result


_compiled_metrics = njit(cache=True)(_metrics_loop) if njit is not None else None


def stable_seed(*values: object) -> int:
    text = "|".join(map(str, values)).encode()
    return int.from_bytes(hashlib.sha256(text).digest()[:4], "little")


def prepare_predictions(frame: pd.DataFrame) -> pd.DataFrame:
    frame = frame[["master_idx", "y_true", "y_score"]].copy()
    frame = frame.replace([np.inf, -np.inf], np.nan).dropna()
    frame["master_idx"] = frame["master_idx"].astype(np.int64)
    if frame["master_idx"].duplicated().any():
        raise ValueError("Repeated held-out observation IDs")
    if not set(frame["y_true"]).issubset({0, 1}):
        raise ValueError("Nonbinary held-out labels")
    frame["y_true"] = frame["y_true"].astype(np.int8)
    return frame.set_index("master_idx").sort_index()


def score_groups(labels: np.ndarray, scores: np.ndarray) -> tuple:
    order = np.argsort(-scores, kind="stable")
    ordered = scores[order]
    starts = np.r_[0, np.flatnonzero(ordered[1:] != ordered[:-1]) + 1]
    return order, starts, labels[order].astype(float)


def weighted_metrics(weights: np.ndarray, groups: tuple, k: int = 10) -> np.ndarray:
    """Weighted AUROC, log2(AP/prior), AP and precision-at-k."""
    order, starts, labels = groups
    if _compiled_metrics is not None:
        return _compiled_metrics(weights, order, starts, labels, k)
    ordered = np.take(weights, order, axis=1)
    positive = np.add.reduceat(ordered * labels, starts, axis=1)
    negative = np.add.reduceat(ordered * (1 - labels), starts, axis=1)
    cumulative_positive = positive.cumsum(axis=1)
    cumulative_negative = negative.cumsum(axis=1)
    n_positive = cumulative_positive[:, -1]
    n_negative = cumulative_negative[:, -1]
    negatives_below = n_negative[:, None] - cumulative_negative
    auc = (positive * (negatives_below + 0.5 * negative)).sum(axis=1)
    auc /= n_positive * n_negative
    precision = np.divide(
        cumulative_positive,
        cumulative_positive + cumulative_negative,
        out=np.zeros_like(cumulative_positive),
        where=(cumulative_positive + cumulative_negative) > 0,
    )
    ap = (positive * precision).sum(axis=1) / n_positive
    prior = n_positive / (n_positive + n_negative)
    cumulative = ordered.cumsum(axis=1)
    retained = np.minimum(ordered, np.maximum(0, k - (cumulative - ordered)))
    pr_at_k = (retained * labels).sum(axis=1) / retained.sum(axis=1)
    return np.column_stack([auc, np.log2(ap / prior), ap, pr_at_k])


def bootstrap_group(
    frames: dict[str, pd.DataFrame], n_bootstrap: int, seed: int, k: int = 10
) -> tuple[dict, dict]:
    """Share stratified resamples among models with identical observations."""
    if not frames or n_bootstrap < 2 or k < 1:
        raise ValueError("Require predictions, at least two replicates and positive k")
    first = next(iter(frames.values()))
    labels = first["y_true"].to_numpy()
    positive = np.flatnonzero(labels == 1)
    negative = np.flatnonzero(labels == 0)
    if min(len(positive), len(negative)) == 0:
        raise ValueError("A held-out fold lacks a class")
    prepared = {}
    for name, frame in frames.items():
        if not frame.index.equals(first.index) or not np.array_equal(
            frame["y_true"].to_numpy(), labels
        ):
            raise ValueError("Bootstrap observations or labels are not aligned")
        prepared[name] = score_groups(labels, frame["y_score"].to_numpy())
    unit_weights = np.ones((1, len(labels)), dtype=float)
    points = {
        name: weighted_metrics(unit_weights, g, k)[0] for name, g in prepared.items()
    }
    draws = {name: np.empty((n_bootstrap, 4)) for name in frames}
    rng = np.random.default_rng(seed)
    for start in range(0, n_bootstrap, 48):
        stop = min(start + 48, n_bootstrap)
        weights = np.empty((stop - start, len(labels)), dtype=float)
        # Bincounts of uniform resampled indices have the exact multinomial
        # bootstrap distribution, without a slow binomial draw for every cell.
        for indices in (positive, negative):
            n = len(indices)
            sampled = rng.integers(n, size=(stop - start, n))
            sampled += np.arange(stop - start)[:, None] * n
            weights[:, indices] = np.bincount(
                sampled.ravel(), minlength=(stop - start) * n
            ).reshape(stop - start, n)
        for name, groups in prepared.items():
            draws[name][start:stop] = weighted_metrics(weights, groups, k)
    return points, draws


def bh(values: pd.Series) -> pd.Series:
    output = pd.Series(np.nan, index=values.index, dtype=float)
    ordered = pd.to_numeric(values, errors="coerce").dropna().sort_values()
    if not ordered.empty:
        q = ordered.to_numpy() * len(ordered) / np.arange(1, len(ordered) + 1)
        output.loc[ordered.index] = np.clip(np.minimum.accumulate(q[::-1])[::-1], 0, 1)
    return output


def bootstrap_context(
    root: Path,
    task: str,
    scope: str,
    operation: str,
    embeddings: list[str],
    n_bootstrap: int = 1000,
    paired_comparisons: bool = False,
) -> tuple[pd.DataFrame, pd.DataFrame]:
    if n_bootstrap < 2:
        raise ValueError("At least two bootstrap replicates are required")
    operations = ("concat", "product", "sum") if operation == "best" else (operation,)
    if any(candidate not in {"concat", "product", "sum"} for candidate in operations):
        raise ValueError(f"Unrecognized pair operation: {operation}")
    context = {"task": task, "scope": scope, "operation": operation}
    models: dict = {}
    selected_operations, selected_aurocs = {}, {}
    pr_k = set()
    for embedding in embeddings:
        for candidate in operations:
            directory = root / task / scope / embedding / candidate
            paths = [
                path
                for path in directory.glob("*_results.pkl")
                if not path.is_symlink()
            ]
            if len(paths) != 1:
                raise ValueError(
                    f"Expected one prediction file in {directory}, found {len(paths)}"
                )
            with paths[0].open("rb") as handle:
                saved = pickle.load(handle)
            pr_k.add(int(saved.get("settings", {}).get("pr_k", 10)))
            for classifier, payload in saved["model_payloads"].items():
                classifier = "mlp" if classifier == "multilabel_mlp" else classifier
                key = (classifier, embedding)
                if operation == "best":
                    rows = pd.DataFrame(payload["rows"])
                    aucs = pd.to_numeric(rows["outer_AUC"], errors="coerce")
                    if len(aucs) != 3 or not np.isfinite(aucs).all():
                        warnings.warn(
                            f"No three-fold AUROC for {directory}, {classifier}"
                        )
                        continue
                    mean_auroc = float(aucs.mean())
                    # Keep the first operation on ties; selection is fixed during bootstrap.
                    if mean_auroc <= selected_aurocs.get(key, -np.inf):
                        continue
                predictions = {
                    int(fold): prepare_predictions(frame)
                    for fold, frame in payload["outer_predictions"].items()
                }
                if len(predictions) != 3 or any(
                    frame["y_true"].nunique() != 2 for frame in predictions.values()
                ):
                    warnings.warn(
                        f"No three-fold bootstrap for {directory}, {classifier}"
                    )
                    continue
                models.setdefault(classifier, {})[embedding] = predictions
                selected_operations[key] = candidate
                if operation == "best":
                    selected_aurocs[key] = mean_auroc
    if len(pr_k) > 1:
        raise ValueError(f"Inconsistent precision-at-k settings: {pr_k}")
    k = next(iter(pr_k), 10)
    if k < 1:
        raise ValueError("Precision-at-k requires positive k")
    summaries, comparisons = [], []
    for classifier, by_embedding in models.items():
        print(
            f"  {task}/{scope}/{operation}: {classifier}, {len(by_embedding)} embeddings",
            flush=True,
        )
        names = sorted(by_embedding)
        folds = sorted(set.intersection(*(set(v) for v in by_embedding.values())))
        if len(folds) != 3:
            raise ValueError(
                f"Expected three outer folds: {context}, {classifier}, {folds}"
            )
        own_points = {name: [] for name in names}
        own_draws = {name: [] for name in names}
        fold_frames, fold_points, fold_draws = {}, {}, {}
        for fold in folds:
            frames = {name: by_embedding[name][fold] for name in names}
            identical: dict[bytes, dict] = {}
            for name, frame in frames.items():
                fingerprint = hashlib.sha256(frame.index.to_numpy().tobytes()).digest()
                identical.setdefault(fingerprint, {})[name] = frame
            for fingerprint, group in identical.items():
                points, draws = bootstrap_group(
                    group,
                    n_bootstrap,
                    stable_seed(
                        task, scope, operation, classifier, fold, fingerprint.hex()
                    ),
                    k,
                )
                for name in group:
                    own_points[name].append(points[name])
                    own_draws[name].append(draws[name])
            if paired_comparisons:
                fold_frames[fold] = frames
                fold_points[fold] = {name: own_points[name][-1] for name in names}
                fold_draws[fold] = {name: own_draws[name][-1] for name in names}
        for name in names:
            point = np.mean(own_points[name], axis=0)
            draws = np.mean(own_draws[name], axis=0)
            intervals = np.quantile(draws, [0.025, 0.975], axis=0)
            summaries.append(
                {
                    **context,
                    "classifier": classifier,
                    "embedding": name,
                    "selected_operation": selected_operations[classifier, name],
                    "AUROC": selected_aurocs.get((classifier, name), point[0]),
                    "AUROC_CI95_low": intervals[0, 0],
                    "AUROC_CI95_high": intervals[1, 0],
                    "adjusted_AUPRC": point[1],
                    "adjusted_AUPRC_CI95_low": intervals[0, 1],
                    "adjusted_AUPRC_CI95_high": intervals[1, 1],
                    "AUPRC": point[2],
                    "AUPRC_CI95_low": intervals[0, 2],
                    "AUPRC_CI95_high": intervals[1, 2],
                    "PR@10": point[3],
                    "PR@10_CI95_low": intervals[0, 3],
                    "PR@10_CI95_high": intervals[1, 3],
                    "n_outer_folds": len(folds),
                    "bootstrap_replicates": n_bootstrap,
                }
            )
        if not paired_comparisons:
            continue
        for name_1, name_2 in combinations(names, 2):
            family = comparison_family(name_1, name_2)
            if family is None:
                continue
            paired_points, paired_draws = [], []
            observation_counts = np.zeros(2, dtype=int)
            for fold in folds:
                first, second = fold_frames[fold][name_1], fold_frames[fold][name_2]
                common = first.index.intersection(second.index).sort_values()
                aligned = {name_1: first.loc[common], name_2: second.loc[common]}
                labels = aligned[name_1]["y_true"].to_numpy()
                if len(np.unique(labels)) != 2:
                    break
                if first.index.equals(second.index):
                    points, draws = fold_points[fold], fold_draws[fold]
                else:
                    points, draws = bootstrap_group(
                        aligned,
                        n_bootstrap,
                        stable_seed(
                            task, scope, operation, classifier, fold, name_1, name_2
                        ),
                        k,
                    )
                paired_points.append([points[name_1], points[name_2]])
                paired_draws.append(draws[name_1] - draws[name_2])
                observation_counts += [
                    int((labels == 1).sum()),
                    int((labels == 0).sum()),
                ]
            if len(paired_points) != 3:
                warnings.warn(
                    f"Insufficient shared observations: {context}, {name_1}, {name_2}"
                )
                continue
            means = np.mean(paired_points, axis=0)
            differences = np.mean(paired_draws, axis=0)
            for index, metric in enumerate(("AUROC", "adjusted_AUPRC")):
                difference = means[0, index] - means[1, index]
                low, high = np.quantile(differences[:, index], [0.025, 0.975])
                centered = differences[:, index] - difference
                p_value = (1 + int((np.abs(centered) >= abs(difference)).sum())) / (
                    n_bootstrap + 1
                )
                comparisons.append(
                    {
                        **context,
                        "classifier": classifier,
                        "metric": metric,
                        "comparison_family": family,
                        "embedding_1": name_1,
                        "embedding_2": name_2,
                        "operation_1": selected_operations[classifier, name_1],
                        "operation_2": selected_operations[classifier, name_2],
                        "embedding_1_mean": means[0, index],
                        "embedding_2_mean": means[1, index],
                        "mean_difference": difference,
                        "difference_CI95_low": low,
                        "difference_CI95_high": high,
                        "p_value": p_value,
                        "n_paired_observations": int(observation_counts.sum()),
                        "n_positive": int(observation_counts[0]),
                        "n_negative": int(observation_counts[1]),
                        "n_outer_folds": len(folds),
                        "bootstrap_replicates": n_bootstrap,
                        "test": "two-sided centered paired bootstrap",
                        "pairing": "shared observations within each fold; equal-weight fold means",
                    }
                )
    compared = pd.DataFrame(comparisons)
    if not compared.empty:
        compared["p_value_bh"] = compared.groupby(
            ["task", "scope", "operation", "classifier", "metric", "comparison_family"]
        )["p_value"].transform(bh)
    summary = pd.DataFrame(summaries)
    if not summary.empty:
        summary["rank"] = summary.groupby(["task", "scope", "operation", "classifier"])[
            "AUROC"
        ].rank(ascending=False, method="average")
    return summary, compared


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--raw-root", type=Path, default=REPO_ROOT / "results/raw")
    parser.add_argument("--out-root", type=Path, default=REPO_ROOT / "results/tsvs")
    parser.add_argument("--task", required=True, choices=["ng", "sl", "tf", "pombe_ng"])
    parser.add_argument(
        "--scope", default="intersect", choices=["intersect", "all_genes"]
    )
    parser.add_argument(
        "--operation",
        default="concat",
        choices=["concat", "product", "sum", "best"],
        help="best selects each embedding/classifier's saved mean outer-fold AUROC winner, fixed during bootstrap.",
    )
    parser.add_argument("--embeddings", nargs="+", required=True)
    parser.add_argument("--n-bootstrap", type=int, default=1000)
    parser.add_argument("--paired-comparisons", action="store_true")
    args = parser.parse_args()
    summary, compared = bootstrap_context(
        args.raw_root / "gene_pair",
        args.task,
        args.scope,
        args.operation,
        args.embeddings,
        args.n_bootstrap,
        args.paired_comparisons,
    )
    args.out_root.mkdir(parents=True, exist_ok=True)
    stem = f"gene_pair_{args.task}_{args.scope}_{args.operation}_bootstrap"
    summary.to_csv(args.out_root / f"{stem}_summary.tsv", sep="\t", index=False)
    if not compared.empty:
        compared.to_csv(
            args.out_root / f"{stem}_comparisons.tsv", sep="\t", index=False
        )


if __name__ == "__main__":
    main()
