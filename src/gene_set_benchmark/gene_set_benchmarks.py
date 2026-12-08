#!/usr/bin/env python
"""Run matched gene-set benchmarks with ANDES and mean cosine similarity."""

import argparse
import hashlib
import importlib
import json
import multiprocessing as mp
import os
import random
import sys
import time
from pathlib import Path
from typing import Dict, Iterable, List, Sequence, Tuple

import numpy as np
import pandas as pd
from sklearn.metrics import roc_auc_score
from threadpoolctl import threadpool_limits


METHODS = ("ANDES", "cos_sim")
MODES = (("overlap", False), ("no_overlap", True))
MIN_DISTINCT_GENES = 10

_ANDES_STATE = {}


def parse_args():
    parser = argparse.ArgumentParser(
        description=(
            "Compare curated matched gene sets using ANDES and the mean "
            "of all cross-set pairwise cosine similarities."
        )
    )
    parser.add_argument("--embedding-dir", required=True)
    parser.add_argument(
        "--embedding-scope",
        required=True,
        choices=("all_genes", "intersect"),
    )
    parser.add_argument("--dataset-name", required=True)
    parser.add_argument("--geneset1", required=True)
    parser.add_argument("--geneset2", required=True)
    parser.add_argument("--matched-pairs", required=True)
    parser.add_argument("--andes-root", required=True)
    parser.add_argument("--out-root", required=True)
    parser.add_argument("--n-jobs", type=int, default=24)
    parser.add_argument("--n-iterations", type=int, default=1000)
    parser.add_argument("--min-set-size", type=int, default=10)
    parser.add_argument("--max-set-size", type=int, default=300)
    parser.add_argument("--random-state", type=int, default=42)
    parser.add_argument(
        "--make-temporal-new-only-cohort",
        action="store_true",
        help=(
            "For same-term temporal matches, define geneset1 as newly "
            "annotated genes (geneset1 - geneset2), retain the complete "
            "geneset2 baseline cohort, and restrict both databases to the "
            "matched terms."
        ),
    )
    parser.add_argument(
        "--skip-completed",
        action="store_true",
        help="Skip each method/mode whose complete output bundle exists.",
    )
    return parser.parse_args()


def stable_seed(*parts) -> int:
    text = "::".join(str(part) for part in parts)
    return int(hashlib.md5(text.encode("utf-8")).hexdigest()[:8], 16)


def read_gmt(path: Path) -> Dict[str, List[str]]:
    result = {}
    with path.open("r", encoding="utf-8") as handle:
        for line_number, line in enumerate(handle, start=1):
            fields = line.rstrip("\n").split("\t")
            if len(fields) < 2:
                raise ValueError(
                    "Malformed GMT line {} in {}".format(line_number, path)
                )
            result[fields[0]] = [str(gene) for gene in fields[2:] if gene]
    return result


def read_matched_pairs(path: Path) -> List[Tuple[str, str]]:
    pairs = []
    with path.open("r", encoding="utf-8") as handle:
        for line_number, line in enumerate(handle, start=1):
            if not line.strip():
                continue
            fields = line.rstrip("\n").split("\t")
            if len(fields) < 2:
                raise ValueError(
                    "Malformed matched-pair line {} in {}".format(
                        line_number, path
                    )
                )
            pairs.append((fields[0], fields[1]))
    if not pairs:
        raise ValueError("No matched pairs found in {}".format(path))
    return pairs


def make_temporal_new_vs_old_cohorts(
    gene_sets1: Dict[str, List[str]],
    gene_sets2: Dict[str, List[str]],
    matched_pairs: Sequence[Tuple[str, str]],
):
    """Build selected new-only queries and complete historical cohorts."""
    mismatched = [
        (term1, term2)
        for term1, term2 in matched_pairs
        if term1 != term2
    ]
    if mismatched:
        raise ValueError(
            "--make-temporal-new-only-cohort requires term1 == term2 "
            "for every matched pair; found {}".format(mismatched[0])
        )

    selected_terms = sorted({term1 for term1, _ in matched_pairs})
    new_only = {}
    old_complete = {}
    counts = {}
    for term in selected_terms:
        if term not in gene_sets1 or term not in gene_sets2:
            continue
        set1 = set(gene_sets1[term])
        set2 = set(gene_sets2[term])
        shared = set1.intersection(set2)
        term_new_only = sorted(set1.difference(set2))
        term_old_complete = sorted(set2)
        new_only[term] = term_new_only
        old_complete[term] = term_old_complete
        counts[term] = {
            "newer_file_before": len(set1),
            "baseline_file_before": len(set2),
            "preexisting_genes_removed_from_newer": len(shared),
            "new_only_genes": len(term_new_only),
            "baseline_genes_retained": len(term_old_complete),
        }
    return new_only, old_complete, counts


def find_embedding_files(embedding_dir: Path) -> Tuple[Path, Path]:
    csv_files = sorted(embedding_dir.glob("*.csv"))
    txt_files = sorted(embedding_dir.glob("*.txt"))
    if len(csv_files) != 1:
        raise FileNotFoundError(
            "Expected exactly one embedding CSV in {}, found {}".format(
                embedding_dir, len(csv_files)
            )
        )
    if len(txt_files) != 1:
        raise FileNotFoundError(
            "Expected exactly one gene-list TXT in {}, found {}".format(
                embedding_dir, len(txt_files)
            )
        )
    return csv_files[0], txt_files[0]


def load_embedding(embedding_dir: Path):
    embedding_csv, gene_list_txt = find_embedding_files(embedding_dir)
    vectors = np.loadtxt(
        str(embedding_csv), delimiter=",", dtype=np.float32, ndmin=2
    )
    with gene_list_txt.open("r", encoding="utf-8") as handle:
        genes = [line.strip() for line in handle if line.strip()]
    if vectors.shape[0] != len(genes):
        raise ValueError(
            "Embedding rows ({}) do not match gene IDs ({}) in {}".format(
                vectors.shape[0], len(genes), embedding_dir
            )
        )
    if len(set(genes)) != len(genes):
        raise ValueError(
            "Duplicate gene IDs remain in {}".format(gene_list_txt)
        )
    if not np.all(np.isfinite(vectors)):
        raise ValueError("Embedding contains non-finite values: {}".format(
            embedding_csv
        ))

    norms = np.linalg.norm(vectors, axis=1)
    zero_norm = norms == 0
    safe_norms = norms.copy()
    safe_norms[zero_norm] = 1.0
    normalized = vectors / safe_norms[:, None]
    return (
        normalized.astype(np.float32, copy=False),
        genes,
        embedding_csv,
        gene_list_txt,
        int(zero_norm.sum()),
    )


def selected_term_indices(
    gene_sets: Dict[str, List[str]],
    selected_terms: Sequence[str],
    gene_to_index: Dict[str, int],
    min_size: int,
    max_size: int,
    side: str,
):
    mappings = {}
    rows = []
    for term in selected_terms:
        raw_genes = set(gene_sets.get(term, []))
        indices = sorted(
            {gene_to_index[gene] for gene in raw_genes if gene in gene_to_index}
        )
        keep = min_size <= len(indices) <= max_size
        if term not in gene_sets:
            reason = "term_missing_from_gmt"
        elif len(indices) < min_size:
            reason = "below_min_size_after_embedding_filter"
        elif len(indices) > max_size:
            reason = "above_max_size_after_embedding_filter"
        else:
            reason = "kept"
            mappings[term] = indices
        rows.append(
            {
                "side": side,
                "term": term,
                "n_genes_gmt": len(raw_genes),
                "n_genes_in_embedding": len(indices),
                "retained": keep,
                "reason": reason,
            }
        )
    return mappings, rows


def background_indices(
    gene_sets: Dict[str, List[str]], gene_to_index: Dict[str, int]
) -> List[int]:
    genes = set()
    for values in gene_sets.values():
        genes.update(values)
    return sorted(
        {gene_to_index[gene] for gene in genes if gene in gene_to_index}
    )


def output_dir(
    out_root: Path,
    method: str,
    mode: str,
    scope: str,
    dataset: str,
    embedding: str,
) -> Path:
    return out_root / method / mode / scope / dataset / embedding


def expected_outputs(directory: Path, embedding: str, method: str):
    paths = [
        directory / "{}_scores.csv".format(embedding),
        directory / "{}_matched_pair_ranks.csv".format(embedding),
        directory / "{}_term_auroc.csv".format(embedding),
        directory / "{}_summary.csv".format(embedding),
        directory / "{}_term_diagnostics.csv".format(embedding),
        directory / "{}_metadata.json".format(embedding),
    ]
    if method == "ANDES":
        paths.append(directory / "{}_raw_scores.csv".format(embedding))
    return paths


def outputs_complete(paths: Iterable[Path]) -> bool:
    return all(path.is_file() and path.stat().st_size > 0 for path in paths)


def write_csv_atomic(frame: pd.DataFrame, path: Path, index: bool = False):
    path.parent.mkdir(parents=True, exist_ok=True)
    temporary = path.with_name(path.name + ".tmp")
    frame.to_csv(temporary, index=index)
    os.replace(str(temporary), str(path))


def write_json_atomic(payload: dict, path: Path):
    path.parent.mkdir(parents=True, exist_ok=True)
    temporary = path.with_name(path.name + ".tmp")
    with temporary.open("w", encoding="utf-8") as handle:
        json.dump(payload, handle, indent=2, sort_keys=True)
        handle.write("\n")
    os.replace(str(temporary), str(path))


def import_andes(andes_root: Path):
    source_dir = andes_root / "src"
    if not (source_dir / "set_analysis_func.py").is_file():
        raise FileNotFoundError(
            "Missing ANDES set_analysis_func.py under {}".format(source_dir)
        )
    sys.path.insert(0, str(source_dir))
    return importlib.import_module("set_analysis_func")


def _andes_worker(job):
    term1, term2, seed = job
    random.seed(seed)
    state = _ANDES_STATE
    raw_score, z_score = state["module"].andes(
        (term1, term2),
        matrix=state["matrix"],
        g1_term2index=state["term1_indices"],
        g2_term2index=state["term2_indices"],
        g1_population=state["population1"],
        g2_population=state["population2"],
        ite=state["n_iterations"],
        distinct=state["distinct"],
    )
    return term1, term2, float(raw_score), float(z_score)


def run_andes_scores(
    andes_module,
    similarity_matrix: np.ndarray,
    term1_indices: Dict[str, List[int]],
    term2_indices: Dict[str, List[int]],
    population1: Sequence[int],
    population2: Sequence[int],
    n_iterations: int,
    distinct: bool,
    n_jobs: int,
    random_state: int,
    dataset_name: str,
):
    terms1 = sorted(term1_indices)
    terms2 = sorted(term2_indices)
    jobs = [
        (
            term1,
            term2,
            stable_seed(
                random_state,
                dataset_name,
                "no_overlap" if distinct else "overlap",
                term1,
                term2,
            ),
        )
        for term1 in terms1
        for term2 in terms2
    ]

    global _ANDES_STATE
    _ANDES_STATE = {
        "module": andes_module,
        "matrix": similarity_matrix,
        "term1_indices": term1_indices,
        "term2_indices": term2_indices,
        "population1": list(population1),
        "population2": list(population2),
        "n_iterations": n_iterations,
        "distinct": distinct,
    }

    if jobs and n_jobs > 1:
        context = mp.get_context("fork")
        with context.Pool(processes=n_jobs) as pool:
            results = pool.map(_andes_worker, jobs, chunksize=1)
    else:
        results = [_andes_worker(job) for job in jobs]

    raw = pd.DataFrame(np.nan, index=terms1, columns=terms2)
    zscores = pd.DataFrame(np.nan, index=terms1, columns=terms2)
    for term1, term2, raw_score, z_score in results:
        raw.loc[term1, term2] = raw_score
        zscores.loc[term1, term2] = z_score
    return raw, zscores


def run_mean_cosine_scores(
    normalized_vectors: np.ndarray,
    term1_indices: Dict[str, List[int]],
    term2_indices: Dict[str, List[int]],
    distinct: bool,
):
    """Return the exact mean of every cross-set pairwise cosine."""
    terms1 = sorted(term1_indices)
    terms2 = sorted(term2_indices)
    scores = pd.DataFrame(np.nan, index=terms1, columns=terms2)

    term2_sets = {
        term: set(indices) for term, indices in term2_indices.items()
    }
    for term1 in terms1:
        indices1 = term1_indices[term1]
        set1 = set(indices1)
        centroid1 = normalized_vectors[indices1].mean(axis=0)
        for term2 in terms2:
            indices2 = term2_sets[term2]
            if distinct:
                indices2 = indices2.difference(set1)
                if len(indices2) < MIN_DISTINCT_GENES:
                    scores.loc[term1, term2] = 0.0
                    continue
            indices2_list = list(indices2)
            centroid2 = normalized_vectors[indices2_list].mean(axis=0)
            # Bilinearity makes this exactly mean(cos(g1, g2)) over all pairs.
            scores.loc[term1, term2] = float(
                np.dot(centroid1, centroid2)
            )
    return scores


def matched_pair_ranks(
    scores: pd.DataFrame,
    matched_pairs: Sequence[Tuple[str, str]],
    term1_indices: Dict[str, List[int]],
    term2_indices: Dict[str, List[int]],
    distinct: bool,
):
    rows = []
    for term1, term2 in matched_pairs:
        if term1 not in scores.index:
            rows.append(
                {
                    "term1": term1,
                    "term2": term2,
                    "score": np.nan,
                    "rank": np.nan,
                    "n_candidates": len(scores.columns),
                    "reciprocal_rank": np.nan,
                    "normalized_rank_score": np.nan,
                    "n_term1_genes": len(term1_indices.get(term1, [])),
                    "n_term2_genes_evaluated": np.nan,
                    "status": "term1_not_retained",
                }
            )
            continue
        if term2 not in scores.columns:
            rows.append(
                {
                    "term1": term1,
                    "term2": term2,
                    "score": np.nan,
                    "rank": np.nan,
                    "n_candidates": len(scores.columns),
                    "reciprocal_rank": np.nan,
                    "normalized_rank_score": np.nan,
                    "n_term1_genes": len(term1_indices.get(term1, [])),
                    "n_term2_genes_evaluated": np.nan,
                    "status": "term2_not_retained",
                }
            )
            continue

        candidate_scores = scores.loc[term1].dropna()
        ranks = candidate_scores.rank(ascending=False, method="min")
        score = scores.loc[term1, term2]
        rank = ranks.get(term2, np.nan)
        n_candidates = int(len(candidate_scores))
        if distinct:
            n_term2 = len(
                set(term2_indices[term2]).difference(term1_indices[term1])
            )
        else:
            n_term2 = len(term2_indices[term2])
        if np.isfinite(rank):
            reciprocal_rank = 1.0 / float(rank)
            if n_candidates <= 1:
                normalized_rank_score = 1.0
            else:
                normalized_rank_score = 1.0 - (
                    (float(rank) - 1.0) / (n_candidates - 1.0)
                )
            status = (
                "below_distinct_min_size"
                if distinct and n_term2 < MIN_DISTINCT_GENES
                else "ok"
            )
        else:
            reciprocal_rank = np.nan
            normalized_rank_score = np.nan
            status = "score_missing"
        rows.append(
            {
                "term1": term1,
                "term2": term2,
                "score": score,
                "rank": rank,
                "n_candidates": n_candidates,
                "reciprocal_rank": reciprocal_rank,
                "normalized_rank_score": normalized_rank_score,
                "n_term1_genes": len(term1_indices[term1]),
                "n_term2_genes_evaluated": n_term2,
                "status": status,
            }
        )
    return pd.DataFrame(rows)


def term_retrieval_aurocs(
    scores: pd.DataFrame,
    matched_pairs: Sequence[Tuple[str, str]],
    method: str,
    mode: str,
    scope: str,
    dataset: str,
    embedding: str,
    term1_indices=None,
    term2_indices=None,
):
    """Calculate target-set retrieval AUROC separately for each source term."""
    positives_by_term1 = {}
    for term1, term2 in matched_pairs:
        positives_by_term1.setdefault(term1, set()).add(term2)

    rows = []
    for term1 in sorted(positives_by_term1):
        positive_terms = positives_by_term1[term1]
        if term1 not in scores.index:
            rows.append(
                {
                    "method": method,
                    "mode": mode,
                    "embedding_scope": scope,
                    "dataset": dataset,
                    "embedding": embedding,
                    "term1": term1,
                    "AUROC": np.nan,
                    "n_candidates_scored": 0,
                    "n_positive_total": len(positive_terms),
                    "n_positive_retained": 0,
                    "n_positive_missing": len(positive_terms),
                    "n_negative": 0,
                    "positive_prevalence": np.nan,
                    "status": "term1_not_retained",
                }
            )
            continue

        candidate_scores = pd.to_numeric(
            scores.loc[term1], errors="coerce"
        )
        if mode == "no_overlap" and term1_indices is not None and term2_indices is not None:
            # Distinct-size placeholders remain rankable but are not AUROC scores.
            source = set(term1_indices[term1])
            candidate_scores = candidate_scores[
                [
                    len(set(term2_indices[term2]).difference(source)) >= MIN_DISTINCT_GENES
                    for term2 in candidate_scores.index
                ]
            ]
        candidate_scores = candidate_scores[
            np.isfinite(candidate_scores.to_numpy())
        ]
        retained_terms = set(candidate_scores.index)
        retained_positives = positive_terms.intersection(retained_terms)
        n_positive = len(retained_positives)
        n_negative = len(candidate_scores) - n_positive

        if n_positive == 0:
            auroc = np.nan
            status = "no_positive_candidates"
        elif n_negative == 0:
            auroc = np.nan
            status = "no_negative_candidates"
        else:
            labels = np.asarray(
                [
                    int(term2 in positive_terms)
                    for term2 in candidate_scores.index
                ],
                dtype=np.int8,
            )
            auroc = float(roc_auc_score(labels, candidate_scores.to_numpy()))
            status = (
                "ok"
                if n_positive == len(positive_terms)
                else "partial_positive_coverage"
            )

        rows.append(
            {
                "method": method,
                "mode": mode,
                "embedding_scope": scope,
                "dataset": dataset,
                "embedding": embedding,
                "term1": term1,
                "AUROC": auroc,
                "n_candidates_scored": len(candidate_scores),
                "n_positive_total": len(positive_terms),
                "n_positive_retained": n_positive,
                "n_positive_missing": len(positive_terms) - n_positive,
                "n_negative": n_negative,
                "positive_prevalence": (
                    n_positive / len(candidate_scores)
                    if len(candidate_scores)
                    else np.nan
                ),
                "status": status,
            }
        )
    return pd.DataFrame(rows)


def summarize_ranks(
    rank_frame: pd.DataFrame,
    term_auroc_frame: pd.DataFrame,
    method: str,
    mode: str,
    scope: str,
    dataset: str,
    embedding: str,
    runtime_seconds: float,
):
    valid = rank_frame[
        rank_frame["rank"].notna()
        & (rank_frame["status"].isin(["ok", "below_distinct_min_size"]))
    ]
    valid_term_aurocs = term_auroc_frame[
        term_auroc_frame["AUROC"].notna()
    ]
    return pd.DataFrame(
        [
            {
                "method": method,
                "mode": mode,
                "embedding_scope": scope,
                "dataset": dataset,
                "embedding": embedding,
                "n_matched_pairs_total": len(rank_frame),
                "n_matched_pairs_scored": len(valid),
                "n_matched_pairs_ok": int((valid["status"] == "ok").sum()),
                "mean_rank": valid["rank"].mean(),
                "median_rank": valid["rank"].median(),
                "mean_reciprocal_rank": valid["reciprocal_rank"].mean(),
                "mean_normalized_rank_score": valid[
                    "normalized_rank_score"
                ].mean(),
                "fraction_rank_1": (valid["rank"] == 1).mean(),
                "fraction_rank_le_5": (valid["rank"] <= 5).mean(),
                "n_term_aurocs_total": len(term_auroc_frame),
                "n_term_aurocs_scored": len(valid_term_aurocs),
                "mean_term_AUROC": valid_term_aurocs["AUROC"].mean(),
                "median_term_AUROC": valid_term_aurocs["AUROC"].median(),
                "runtime_seconds": runtime_seconds,
            }
        ]
    )


def save_result_bundle(
    directory: Path,
    embedding: str,
    method: str,
    mode: str,
    scores: pd.DataFrame,
    raw_scores: pd.DataFrame,
    ranks: pd.DataFrame,
    term_aurocs: pd.DataFrame,
    summary: pd.DataFrame,
    diagnostics: pd.DataFrame,
    metadata: dict,
):
    paths = expected_outputs(directory, embedding, method)
    path_by_suffix = {path.name: path for path in paths}
    write_csv_atomic(
        scores,
        path_by_suffix["{}_scores.csv".format(embedding)],
        index=True,
    )
    write_csv_atomic(
        ranks,
        path_by_suffix["{}_matched_pair_ranks.csv".format(embedding)],
    )
    write_csv_atomic(
        term_aurocs,
        path_by_suffix["{}_term_auroc.csv".format(embedding)],
    )
    write_csv_atomic(
        summary,
        path_by_suffix["{}_summary.csv".format(embedding)],
    )
    write_csv_atomic(
        diagnostics,
        path_by_suffix["{}_term_diagnostics.csv".format(embedding)],
    )
    if method == "ANDES":
        write_csv_atomic(
            raw_scores,
            path_by_suffix["{}_raw_scores.csv".format(embedding)],
            index=True,
        )
    write_json_atomic(
        metadata,
        path_by_suffix["{}_metadata.json".format(embedding)],
    )


def validate_args(args):
    if args.n_jobs < 1:
        raise ValueError("--n-jobs must be at least 1")
    if args.n_iterations < 1:
        raise ValueError("--n-iterations must be at least 1")
    if args.min_set_size != MIN_DISTINCT_GENES:
        raise ValueError(
            "--min-set-size must be {} to match ANDES distinct-mode "
            "behavior".format(MIN_DISTINCT_GENES)
        )
    if args.max_set_size < args.min_set_size:
        raise ValueError("--max-set-size must be >= --min-set-size")


def main():
    args = parse_args()
    validate_args(args)
    started = time.time()

    embedding_dir = Path(args.embedding_dir)
    geneset1_path = Path(args.geneset1)
    geneset2_path = Path(args.geneset2)
    matched_pairs_path = Path(args.matched_pairs)
    andes_root = Path(args.andes_root)
    out_root = Path(args.out_root)
    embedding = embedding_dir.name

    for path in (
        embedding_dir,
        geneset1_path,
        geneset2_path,
        matched_pairs_path,
        andes_root,
    ):
        if not path.exists():
            raise FileNotFoundError("Missing required input: {}".format(path))

    pending = []
    for method in METHODS:
        for mode, distinct in MODES:
            directory = output_dir(
                out_root,
                method,
                mode,
                args.embedding_scope,
                args.dataset_name,
                embedding,
            )
            paths = expected_outputs(directory, embedding, method)
            if args.skip_completed and outputs_complete(paths):
                print(
                    "Skipping complete bundle: {} {} {} {} {}".format(
                        method,
                        mode,
                        args.embedding_scope,
                        args.dataset_name,
                        embedding,
                    ),
                    flush=True,
                )
            else:
                pending.append((method, mode, distinct, directory))

    if not pending:
        print("All output bundles already complete.", flush=True)
        return

    print(
        "Loading {} | scope={} | dataset={}".format(
            embedding, args.embedding_scope, args.dataset_name
        ),
        flush=True,
    )
    load_start = time.time()
    (
        normalized_vectors,
        genes,
        embedding_csv,
        gene_list_txt,
        n_zero_norm,
    ) = load_embedding(embedding_dir)
    embedding_load_seconds = time.time() - load_start
    gene_sets1 = read_gmt(geneset1_path)
    gene_sets2 = read_gmt(geneset2_path)
    matched_pairs = read_matched_pairs(matched_pairs_path)
    selected_terms1 = sorted({term1 for term1, _ in matched_pairs})
    selected_terms2 = sorted({term2 for _, term2 in matched_pairs})
    temporal_cohort_counts = {}
    if args.make_temporal_new_only_cohort:
        gene_sets1, gene_sets2, temporal_cohort_counts = (
            make_temporal_new_vs_old_cohorts(
                gene_sets1,
                gene_sets2,
                matched_pairs,
            )
        )
        print(
            "Constructed new-only and complete-baseline cohorts for {}/{} "
            "matched "
            "terms".format(
                len(temporal_cohort_counts),
                len(selected_terms1),
            ),
            flush=True,
        )

    full_embedding_shape = tuple(normalized_vectors.shape)
    relevant_genes = set()
    for values in gene_sets1.values():
        relevant_genes.update(values)
    for values in gene_sets2.values():
        relevant_genes.update(values)
    relevant_rows = [
        index for index, gene in enumerate(genes) if gene in relevant_genes
    ]
    normalized_vectors = normalized_vectors[relevant_rows]
    genes = [genes[index] for index in relevant_rows]
    gene_to_index = {gene: index for index, gene in enumerate(genes)}

    term1_indices, diagnostics1 = selected_term_indices(
        gene_sets1,
        selected_terms1,
        gene_to_index,
        args.min_set_size,
        args.max_set_size,
        "geneset1",
    )
    term2_indices, diagnostics2 = selected_term_indices(
        gene_sets2,
        selected_terms2,
        gene_to_index,
        args.min_set_size,
        args.max_set_size,
        "geneset2",
    )
    diagnostics = pd.DataFrame(diagnostics1 + diagnostics2)
    population1 = background_indices(gene_sets1, gene_to_index)
    population2 = background_indices(gene_sets2, gene_to_index)

    print(
        "Full embedding shape={} | scoring shape={} | retained terms={}/{} "
        "and {}/{} | backgrounds={} and {}".format(
            full_embedding_shape,
            tuple(normalized_vectors.shape),
            len(term1_indices),
            len(selected_terms1),
            len(term2_indices),
            len(selected_terms2),
            len(population1),
            len(population2),
        ),
        flush=True,
    )
    if not term1_indices or not term2_indices:
        raise ValueError(
            "No retained matched terms for one or both gene-set databases"
        )

    needs_andes = any(method == "ANDES" for method, _, _, _ in pending)
    similarity_matrix = None
    similarity_matrix_seconds = 0.0
    andes_module = None
    if needs_andes:
        andes_module = import_andes(andes_root)
        matrix_start = time.time()
        with threadpool_limits(limits=args.n_jobs):
            similarity_matrix = normalized_vectors @ normalized_vectors.T
        similarity_matrix_seconds = time.time() - matrix_start
        print(
            "Built cosine matrix shape={} dtype={} in {:.1f}s".format(
                tuple(similarity_matrix.shape),
                similarity_matrix.dtype,
                similarity_matrix_seconds,
            ),
            flush=True,
        )

    for method, mode, distinct, directory in pending:
        mode_start = time.time()
        if method == "ANDES":
            with threadpool_limits(limits=1):
                raw_scores, scores = run_andes_scores(
                    andes_module,
                    similarity_matrix,
                    term1_indices,
                    term2_indices,
                    population1,
                    population2,
                    args.n_iterations,
                    distinct,
                    args.n_jobs,
                    args.random_state,
                    args.dataset_name,
                )
        else:
            raw_scores = None
            with threadpool_limits(limits=args.n_jobs):
                scores = run_mean_cosine_scores(
                    normalized_vectors,
                    term1_indices,
                    term2_indices,
                    distinct,
                )

        runtime_seconds = time.time() - mode_start
        ranks = matched_pair_ranks(
            scores,
            matched_pairs,
            term1_indices,
            term2_indices,
            distinct,
        )
        term_aurocs = term_retrieval_aurocs(
            scores,
            matched_pairs,
            method,
            mode,
            args.embedding_scope,
            args.dataset_name,
            embedding,
            term1_indices=term1_indices,
            term2_indices=term2_indices,
        )
        summary = summarize_ranks(
            ranks,
            term_aurocs,
            method,
            mode,
            args.embedding_scope,
            args.dataset_name,
            embedding,
            runtime_seconds,
        )
        metadata = {
            "schema_version": "gene_set_matched_ranking_v2",
            "method": method,
            "mode": mode,
            "distinct": distinct,
            "embedding": embedding,
            "embedding_scope": args.embedding_scope,
            "embedding_csv": str(embedding_csv),
            "gene_list_txt": str(gene_list_txt),
            "full_embedding_shape": list(full_embedding_shape),
            "scoring_embedding_shape": list(normalized_vectors.shape),
            "scoring_gene_universe_definition": (
                "embedding genes present in either selected temporal cohort"
                if args.make_temporal_new_only_cohort
                else "embedding genes present in either complete GMT database"
            ),
            "embedding_dtype_for_scoring": str(normalized_vectors.dtype),
            "n_zero_norm_embedding_rows": n_zero_norm,
            "dataset": args.dataset_name,
            "geneset1": str(geneset1_path),
            "geneset2": str(geneset2_path),
            "temporal_new_only_cohort_created": (
                args.make_temporal_new_only_cohort
            ),
            "temporal_cohort_operation": (
                "geneset1[term] - geneset2[term] versus complete "
                "geneset2[term]; both databases restricted to matched terms"
                if args.make_temporal_new_only_cohort
                else None
            ),
            "temporal_cohort_counts_before_embedding_filter": (
                temporal_cohort_counts
                if args.make_temporal_new_only_cohort
                else None
            ),
            "matched_pairs": str(matched_pairs_path),
            "n_matched_pairs": len(matched_pairs),
            "n_selected_terms1": len(selected_terms1),
            "n_selected_terms2": len(selected_terms2),
            "n_retained_terms1": len(term1_indices),
            "n_retained_terms2": len(term2_indices),
            "n_background_genes1": len(population1),
            "n_background_genes2": len(population2),
            "min_set_size": args.min_set_size,
            "max_set_size": args.max_set_size,
            "n_jobs": args.n_jobs,
            "n_iterations": args.n_iterations if method == "ANDES" else None,
            "random_state": args.random_state,
            "embedding_load_seconds": embedding_load_seconds,
            "similarity_matrix_seconds": (
                similarity_matrix_seconds if method == "ANDES" else None
            ),
            "method_runtime_seconds": runtime_seconds,
            "total_task_elapsed_seconds": time.time() - started,
            "score_definition": (
                "ANDES best-match-average z-score"
                if method == "ANDES"
                else (
                    "mean cosine similarity over every cross-set gene pair; "
                    "computed exactly as dot(mean(unit gene vectors))"
                )
            ),
            "rank_definition": (
                "1-based descending rank among retained geneset2 candidates; "
                "rank 1 is best"
            ),
            "term_auroc_definition": (
                "For each geneset1 term, known matched geneset2 terms are "
                "positives and all other retained geneset2 candidates are "
                "negatives; AUROC uses the method score and standard "
                "tie-aware ROC handling. Below-minimum distinct-set "
                "zero placeholders are excluded from AUROC, but retained for ranks."
            ),
        }
        save_result_bundle(
            directory,
            embedding,
            method,
            mode,
            scores,
            raw_scores,
            ranks,
            term_aurocs,
            summary,
            diagnostics,
            metadata,
        )
        print(
            "Saved {} {} results to {} in {:.1f}s".format(
                method, mode, directory, runtime_seconds
            ),
            flush=True,
        )

    print(
        "Finished task in {:.1f}s".format(time.time() - started), flush=True
    )


if __name__ == "__main__":
    main()
