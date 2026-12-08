#!/usr/bin/env python3
"""Subset processed embeddings to the frozen common gene list."""

import argparse
from pathlib import Path
import sys

import pandas as pd

ROOT = Path(__file__).resolve().parents[3]
sys.path.insert(0, str(ROOT / "src/gene_level_benchmark"))
from gene_level_common import load_embedding


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--embedding-root", type=Path, default=ROOT / "data/embeddings")
    parser.add_argument("--genes", type=Path, default=ROOT / "data/intersect_genes.txt")
    parser.add_argument("--embeddings", nargs="+")
    args = parser.parse_args()
    genes = args.genes.read_text().splitlines()
    metadata = pd.read_csv(ROOT / "data/embed_meta.csv")
    names = args.embeddings or [name for name in metadata.iloc[:, 0] if "+" not in name]
    for name in names:
        frame, _ = load_embedding(str(args.embedding_root / "all_genes" / name))
        missing = set(genes) - set(frame.index)
        if missing:
            raise ValueError(
                f"{name} is missing {len(missing)} frozen intersection genes"
            )
        out = args.embedding_root / "intersect" / name
        out.mkdir(parents=True, exist_ok=True)
        frame.loc[genes].to_csv(out / f"{name}.csv", index=False, header=False)
        (out / f"{name}_genelist.txt").write_text("\n".join(genes) + "\n")
        print(f"{name}: {len(genes)} genes")


if __name__ == "__main__":
    main()
