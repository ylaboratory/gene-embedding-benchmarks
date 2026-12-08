from sklearn.decomposition import PCA
import argparse
from pathlib import Path
import numpy as np
from sklearn.cross_decomposition import CCA
from sklearn.preprocessing import StandardScaler
import pandas as pd
import glob
import os


def apply_pca_to_embeddings(embeddings_dict, n_components=10):
    pca_embeddings = {}
    for name, embedding in embeddings_dict.items():
        embedding = StandardScaler().fit_transform(embedding)
        pca = PCA(n_components=n_components, random_state=42)
        embedding_reduced = pca.fit_transform(embedding)
        pca_embeddings[name] = embedding_reduced
    return pca_embeddings


def compute_similarity(emb1, emb2):
    n_components = min(emb1.shape[1], emb2.shape[1])
    cca = CCA(n_components=n_components)
    cca.fit(emb1, emb2)
    # X_c, Y_c = cca.transform(emb1, emb2)
    return cca.score(emb1, emb2)


# Process intersect folder for embeddings and gene lists
def process_intersect(intersect_path):
    subfolders = [f.path for f in os.scandir(intersect_path) if f.is_dir()]
    gene_lists = {}
    embeddings = {}

    for subfolder in subfolders:
        gene_txt_files = glob.glob(os.path.join(subfolder, "*.txt"))
        if gene_txt_files:
            with open(gene_txt_files[0], "r") as f:
                genes = [line.strip() for line in f]
            gene_lists[subfolder] = genes

        csv_files = glob.glob(os.path.join(subfolder, "*.csv"))
        if csv_files:
            embeddings[subfolder] = pd.read_csv(csv_files[0], header=None)

    return gene_lists, embeddings


# Align embeddings to the master gene list
def align_embeddings(gene_lists, embeddings):
    master_gene_list = gene_lists[list(gene_lists.keys())[0]]
    embeddings_aligned = {}

    for subfolder, embedding in embeddings.items():
        embedding.index = gene_lists[subfolder]
        embeddings_aligned[subfolder] = embedding.reindex(master_gene_list)

    return embeddings_aligned


def main():
    root = Path(__file__).resolve().parents[2]
    parser = argparse.ArgumentParser(
        description="Compare PCA-reduced gene embeddings by CCA."
    )
    parser.add_argument(
        "--embedding-root", type=Path, default=root / "data/embeddings/intersect"
    )
    parser.add_argument("--out", type=Path, default=root / "results/tsvs/cca_pca10.tsv")
    parser.add_argument("--n-components", type=int, default=10)
    args = parser.parse_args()
    gene_lists, embeddings = process_intersect(str(args.embedding_root))
    gene_lists = {k: v for k, v in gene_lists.items() if "+" not in Path(k).name}
    embeddings = {k: v for k, v in embeddings.items() if k in gene_lists}
    if not embeddings:
        raise ValueError("No individual embeddings found")
    aligned = align_embeddings(gene_lists, embeddings)
    reduced = apply_pca_to_embeddings(
        {Path(k).name: np.asarray(v) for k, v in aligned.items()}, args.n_components
    )
    names = sorted(reduced)
    matrix = np.zeros((len(names), len(names)))
    for i, name_i in enumerate(names):
        for j, name_j in enumerate(names):
            score = compute_similarity(reduced[name_i], reduced[name_j])
            matrix[i, j] = score
            matrix[j, i] = score
    args.out.parent.mkdir(parents=True, exist_ok=True)
    pd.DataFrame(matrix, index=names, columns=names).to_csv(
        args.out, sep="\t", index_label="embedding"
    )
    print(f"Saved {args.out}")


if __name__ == "__main__":
    main()
