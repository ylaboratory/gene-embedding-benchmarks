"""Canonical embedding names and on-demand concatenated fusions."""

import argparse
import csv
import os
from pathlib import Path
import tempfile

_GROUPS = (
    ("GENEPT-MODEL3", "NODE2VEC"),
    (
        "NODE2VEC",
        "T5",
        "EVO2",
        "GENEPT-MODEL3",
        "FROGS-ARCHS4",
        "SCGPT-HUMAN",
        "MUT2VEC",
    ),
    ("NODE2VEC", "T5", "EVO2", "FROGS-ARCHS4", "SCGPT-HUMAN", "MUT2VEC"),
)
FUSIONS = {
    "+".join(components) + suffix: (components, normalize)
    for components in _GROUPS
    for suffix, normalize in (("__RAW", False), ("__L2", True))
}


def canonical_embeddings(metadata_path):
    """Return metadata base names followed by the six canonical fusions."""
    with open(metadata_path, newline="", encoding="utf-8-sig") as handle:
        names = [row["Embeding"].strip() for row in csv.DictReader(handle)]
    bases = [name for name in names if name and "+" not in name]
    if len(bases) != 42 or len(set(bases)) != 42:
        raise ValueError(f"Expected 42 unique individual embeddings in {metadata_path}")
    return bases + list(FUSIONS)


def _files(folder):
    if not folder.is_dir():
        return [], []
    files = [path for path in folder.iterdir() if path.is_file()]
    return (
        sorted(path for path in files if path.suffix == ".csv"),
        sorted(path for path in files if path.suffix == ".txt"),
    )


def ensure_embedding(embedding_root, scope, name):
    """Reuse an embedding or build a fusion on its components' common genes."""
    folder = Path(embedding_root) / scope / name
    csvs, txts = _files(folder)
    if (
        len(csvs) == len(txts) == 1
        and csvs[0].stat().st_size
        and txts[0].stat().st_size
    ):
        return folder
    if name not in FUSIONS:
        raise FileNotFoundError(
            f"Expected exactly one nonempty CSV and TXT in {folder}; originals are not built"
        )
    if folder.exists() and not folder.is_dir():
        raise ValueError(f"Embedding output is not a directory: {folder}")

    import numpy as np
    import pandas as pd

    components, normalize = FUSIONS[name]
    frames = []
    for component in components:
        source = Path(embedding_root) / scope / component
        source_csvs, source_txts = _files(source)
        if len(source_csvs) != 1 or len(source_txts) != 1:
            raise FileNotFoundError(f"Expected exactly one CSV and TXT in {source}")
        with source_txts[0].open() as handle:
            genes = [line.strip() for line in handle if line.strip()]
        matrix = pd.read_csv(source_csvs[0], header=None).to_numpy(dtype=float)
        if matrix.ndim != 2 or matrix.shape[1] == 0 or matrix.shape[0] != len(genes):
            raise ValueError(f"Invalid matrix dimensions or gene row count in {source}")
        if not genes or not np.isfinite(matrix).all():
            raise ValueError(f"Empty genes or nonfinite embedding values in {source}")
        frame = pd.DataFrame(matrix, index=pd.Index(genes, name="gene"))
        if frame.index.has_duplicates:
            frame = frame.groupby(level=0, sort=False).mean()
        frames.append(frame)

    common = set(frames[0].index)
    for frame in frames[1:]:
        common.intersection_update(frame.index)
    genes = [gene for gene in frames[0].index if gene in common]
    if not genes:
        raise ValueError(f"No common genes for {name} in scope {scope}")
    blocks = []
    for frame in frames:
        block = frame.loc[genes].to_numpy(copy=True)
        if normalize:
            norms = np.linalg.norm(block, axis=1, keepdims=True)
            np.divide(block, norms, out=block, where=norms != 0)
        blocks.append(block)
    matrix = np.concatenate(blocks, axis=1)

    folder.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(prefix=".fusion-", dir=folder.parent) as temporary:
        stage = Path(temporary) / "output"
        stage.mkdir()
        pd.DataFrame(matrix).to_csv(stage / "embedding.csv", index=False, header=False)
        (stage / "genes.txt").write_text("".join(gene + "\n" for gene in genes))
        backup = Path(temporary) / "previous"
        if folder.exists():
            os.replace(folder, backup)
        try:
            os.replace(stage, folder)
        except OSError:
            if backup.exists():
                os.replace(backup, folder)
            raise
    return folder


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--scope", choices=("intersect", "all_genes", "both"), default="both"
    )
    parser.add_argument(
        "--embedding",
        nargs="+",
        metavar="NAME",
        default=list(FUSIONS),
        help="Default: all six canonical fusions",
    )
    parser.add_argument(
        "--data-root",
        type=Path,
        default=Path(
            os.environ.get(
                "BENCHMARK_DATA_ROOT", Path(__file__).resolve().parents[1] / "data"
            )
        ),
    )
    parser.add_argument(
        "--embedding-root",
        "--embeddings-root",
        type=Path,
        default=os.environ.get("BENCHMARK_EMBEDDING_ROOT"),
        help="Default: DATA_ROOT/embeddings",
    )
    args = parser.parse_args()
    unknown = [name for name in args.embedding if name not in FUSIONS]
    if unknown:
        parser.error("Unknown canonical fusion(s): " + ", ".join(unknown))
    root = args.embedding_root or args.data_root / "embeddings"
    scopes = ("intersect", "all_genes") if args.scope == "both" else (args.scope,)
    for scope in scopes:
        for name in dict.fromkeys(args.embedding):
            print(ensure_embedding(root, scope, name), flush=True)


if __name__ == "__main__":
    try:
        main()
    except (ValueError, FileNotFoundError) as error:
        raise SystemExit(str(error))
