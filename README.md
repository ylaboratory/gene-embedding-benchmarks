# Benchmarking gene embeddings from sequence, expression, network, and text models for functional prediction tasks

This repository contains code and datasets for benchmarking gene embedding methods across
individual gene attributes, paired gene interactions, and gene set relationships. This is a
companion resource to our forthcoming study which can be read at the citation below.

> Benchmarking gene embeddings from sequence, expression, network, and text models for functional prediction tasks.
> Zhong J, Li L, Dannenfelser R, and Yao V. bioRxiv (2025)
> [https://doi.org/10.1101/2025.01.29.635607](https://doi.org/10.1101/2025.01.29.635607)

## About

Accurate, data-driven representations of genes are critical for interpreting high-throughput biological data, yet no consensus exists on the most effective embedding strategy for common functional prediction tasks. Here, we present a systematic comparison of 42 published gene embeddings derived from amino acid sequences, DNA sequences, gene expression profiles, protein-protein interaction networks, and biomedical literature. We benchmark each approach across three classes of tasks: predicting individual gene attributes, characterizing paired gene interactions, and assessing gene set relationships. To limit data leakage, we incorporate homology-disjoint, temporal, and cross-species holdouts. Literature-based embeddings were consistently strong performers across these tasks, including for newly annotated and less extensively studied genes, although knowledge already reported in their training corpora may contribute to this performance. Network embeddings performed well on functional and genetic interaction tasks, as did amino acid sequence embeddings on transcription factor target prediction, whereas expression-derived embeddings were well suited for disease-related tasks. Input data type was more strongly associated with performance than embedding construction method, and embedding dimensionality showed little overall association with performance. Our benchmarks clarify the strengths and limitations of current gene embeddings, providing practical guidance for selecting representations for downstream biological applications.

## Organization

This repo is organized into several sections, with the gene embeddings stored on [embedding zenodo](https://zenodo.org/records/16764517) (will be updated soon).
If rerunning all code from the embedding stage, please download these files and put them under the `data` folder in a
new folder called `embeddings/intersect` for the common genes and `embeddings/all_genes` for the full embeddings.
Each embedding folder must contain one headerless numeric CSV and one TXT file with one Entrez gene ID per row, in the same order as the CSV. Method names are listed in `data/embed_meta.csv`.

- `data`: contains datasets and metadata used for benchmarking
  - `gmt`: gene set files used for benchmarking
  - `matched_pairs`: files used to map one annotation to another
  - `obo`: ontology files for hierarchical biological relationships
  - `data_splits`: frozen labels and homology-disjoint splits used in the revised analyses
  - `homology`: human homology groups and the one-to-one human-Pombe ortholog mapping
  - `intersect_genes.txt`: the fixed 11,208-gene intersection
  - `study_scores.tsv`: publication counts, summary lengths, and study scores
  - `slim_sets`: subsets of annotation terms
  - `embed_meta.csv`: metadata file detailing the embedding methods, their training input type, algorithm, and dimension.
- `results`: houses a folder `tsvs` containing tab delimited output files used to recreate all results in the paper, the `plots` directory is a placeholder directory for figures made after running `paper_figures.R`, `supp_tables` contains supplementary workbooks, and new benchmark outputs are written to `raw`
- `run`: portable Slurm templates; select your partition and account when submitting
- `src`: contains the code used for preprocessing, summarizing, and benchmarking embeddings across our functional prediction tasks
  - `gene_level_benchmark`: code used for benchmarking disease gene prediction (OMIM) and gene function prediction (GO).
  - `gene_pair_benchmark`: code used for benchmarking genetic interaction (e.g., SL/NG) and transcription factor target (TF) prediction.
  - `gene_set_benchmark`: code used for benchmarking matching pathways (GO/KEGG) and disease/tissue (OMIM/Brenda).
  - `paper_figures.R`: code used for reproducing exact figures from the paper (uses the outputs in `results/tsvs`)
  - `other`: code used for preprocessing embeddings and conducting the CCA and ANOVA analysis
    - `preprocess_embedding`: code used for preprocessing embeddings

## System requirements

### Hardware requirements

The software runs on most Unix-like operating systems. All analyses can be run on a standard workstation or HPC node. The primary SVM runs use an NVIDIA GPU with RAPIDS cuML; CPU SVMs settings are also available. Gene-set benchmarks and statistical summaries run on the CPU. Runs use eight CPU threads by default.

### Software dependencies

All Python dependencies are specified in env.yml. We recommend using conda for installing all necessary packages. Once conda is installed, get started by creating and activating the virtual environment.

```bash
conda env create -f env.yml
conda activate gene_embed_benchmark
```

For GPU benchmarks, create and activate the separate GPU environment:

```bash
conda env create -f env_gpu.yml
conda activate gene_embed_benchmark_gpu
```

To run the gene set benchmarks, you will also need to install [ANDES](https://pubmed.ncbi.nlm.nih.gov/39231608/). Clone it to `data/ANDES`, or supply its location with `--andes-root`. The benchmark handles overlap settings without editing ANDES.

```bash
git clone https://github.com/ylaboratory/ANDES.git data/ANDES
git -C data/ANDES checkout 3707866cb29ad7ed2017cc23353d96dbb93519e1
```

Please refer to the [ANDES repository](https://github.com/ylaboratory/ANDES) for further setup and usage instructions.

Figure generation requires R with the following packages: ggplot2, data.table, RColorBrewer, ggnewscale, viridis, and patchwork.

## Execution Guide

### Code retrieval

Clone the repository (typically <10 seconds):

```bash
git clone https://github.com/ylaboratory/gene-embedding-benchmarks.git
cd gene-embedding-benchmarks
```

### Data required

- Gene embeddings: Download processed embeddings from Zenodo and place under `data/embeddings/intersect/` and `data/embeddings/all_genes/`. Build the common-gene versions and six fusion embeddings from the individual full embeddings:

```bash
python src/other/preprocess_embedding/create_intersection.py
python src/fusion_embeddings.py
```

- Frozen splits, GMTs, ontologies, slim terms, and matched pairs are included. Use these supplied splits to reproduce the study rather than resampling. They contain 221 GO terms, 115 OMIM terms, and 10 temporal GO terms comparing the 2024 baseline with August 2026 annotations.
- Resources used for creating data splits: Genetic interaction datasets from [BioGRID](https://thebiogrid.org/) v4.4.240, TF-target interactions from [TFBSDB](https://tfbsdb.systemsbiology.net/), and GO/OMIM materials provided in `data/gmt/`, `data/obo/`, `data/slim_sets/`, and `data/matched_pairs/`.

### 1. (Optional) Rebuild embeddings

If you prefer to reconstruct embeddings from scratch, download each embedding from its respective repository. Minor preprocessing may be required depending on format or identifier conventions.
Run preprocessing in: `src/other/preprocess_embedding/preprocess.ipynb`

### 2. Gene-level benchmarks

Data splits used in the study for the gene-level tasks are provided under `data/data_splits/`. The benchmark itself is implemented in: `src/gene_level_benchmark/gene_level_benchmarks.py`. A template script for running the benchmark is provided in: `src/gene_level_benchmark/run_gene_level.sh`. Further usage details can be found in the inline comments of the respective files. CSVs with performance metrics are outputed by these scripts. Run GO, OMIM, or temporal GO with `--task go`, `omim`, or `go_temporal`:

```bash
python src/run_benchmarks.py --benchmark single_gene --task go --scope intersect --embedding GENEPT-MODEL3 --backend gpu
```

This evaluates SVM, random forest, and the joint multilabel MLP. Select classifiers with `--models`; use `--backend cpu` without a GPU. `intersect` uses the common gene list, while `all_genes` uses each embedding's available genes from the frozen splits.
Full coverage retains additional holdout genes where available; add `--holdout-genes data/intersect_genes.txt` to restrict single-gene testing to the common genes.

### 3. Paired-gene interaction benchmarks

Data splits used in the study for the paired-gene tasks are provided under `data/data_splits/`. The benchmark itself is implemented in: `src/gene_pair_benchmark/gene_pair_benchmarks.py`. A template script for running the benchmark is provided in: `src/gene_pair_benchmark/run_gene_pair.sh`. Further usage details can be found in the inline comments of the respective files. CSVs with performance metrics are outputed by these scripts. Tasks are `ng`, `sl`, `tf`, and `pombe_ng`. By default all three pair operations and classifiers are evaluated:

```bash
python src/run_benchmarks.py --benchmark gene_pair --task ng --scope intersect --embedding GENEPT-MODEL3 --backend gpu
```

### 4. Gene-set benchmarks

(Requires ANDES.)

The benchmarking code is located in `src/gene_set_benchmark/`.
A template script for running these analyses is provided in:
`src/gene_set_benchmark/run_andes_batch.sh`. Further usage details can be found in the inline comments of the respective files.

The benchmark evaluates ANDES and mean pairwise cosine similarity, with shared genes removed or retained. Tasks are `kegg_go`, `bto_doid`, and `go_temporal`:

```bash
python src/run_benchmarks.py --benchmark gene_set --task kegg_go --scope intersect --embedding GENEPT-MODEL3
```

Use `--task all` to run a whole benchmark family, and `--scope both` for intersected and full coverage. Paths and resources can be overridden with command-line options; see `python src/run_benchmarks.py --help`. Slurm templates in `run/` run one embedding/coverage combination per array task and contain no site-specific partitions or email settings.

### 5. Additional analyses

Additional analysis scripts are located in `src/other/`, including `cca.py`, `anova.py`, and `jaccard.py`; manuscript figures can be generated using `src/paper_figures.R`.

```bash
conda activate gene_embed_benchmark
python src/other/summarize.py --paired-comparisons
python src/other/anova.py
python src/other/pair_operation_anova.py
Rscript src/paper_figures.R
```

Benchmark summaries are written to `results/tsvs/`, and the scripts expect this directory structure to be present for successful execution (otherwise the output paths should be updated as noted in the comments of each file). We also provide the full set of results used in the manuscript within this repository. Raw predictions, precision-recall curves, and run timings are saved under `results/raw/`, and figures are written to `results/plots/`. To regenerate the figures without fusion embeddings, set `FIGURE_VARIANT=without_concat`.

For paired comparisons using each embedding's best-AUROC operation, use:

```bash
python src/other/paired_bootstrap.py --task sl --operation best --embeddings PPI-RAW BIOCONCEPTVEC-FASTTEXT --paired-comparisons
```
