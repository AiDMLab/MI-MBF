# MI-MBF: Multi-omics Biomarker Discovery for Liver Cancer

This repository contains the analysis code accompanying the manuscript:

**MI-MBF: A Mutual Information–Markov Blanket Feature Selection Algorithm for High-Dimensional Gene Data and Liver Cancer Biomarker Discovery**

The code implements the manuscript workflow for TCGA-LIHC liver cancer biomarker discovery: gene expression preprocessing, MI-MBF feature filtering, WGCNA hub-gene analysis, immune-cell deconvolution, microbiome abundance analysis, mutation/TMB analysis, and multimodal classification.

## Repository structure

```text
.
├── data/
│   ├── expression/      # TCGA-LIHC expression matrices
│   ├── immune/          # LM22 signature matrix
│   ├── microbiome/      # Tissue microbial abundance matrix
│   └── mutation/        # TCGA-LIHC MAF archive
├── scripts/             # Reproducible R analysis scripts
├── results/             # Generated outputs; ignored by git except placeholders
└── figures/             # Optional exported manuscript figures
```

## Data

The manuscript uses TCGA-LIHC data from the Genomic Data Commons / TCGA portal, including:

- transcriptomic profiles for liver tumor and normal samples;
- somatic mutation MAF files;
- sample-level immune deconvolution input matrices;
- tissue microbial abundance profiles.

Current local input files are organized under `data/`. Large generated outputs and intermediate files are intentionally written to `results/` rather than mixed with source code.

## R dependencies

Use R 4.1 or newer. Install the following packages before running the full workflow:

```r
install.packages(c(
  "dplyr", "tidyr", "tidyselect", "ggplot2", "ggpubr",
  "vegan", "e1071", "parallel", "glmnet", "pROC", "caret",
  "infotheo"
))

if (!requireNamespace("BiocManager", quietly = TRUE)) install.packages("BiocManager")
BiocManager::install(c("edgeR", "limma", "WGCNA", "maftools"))
```

## Workflow

Run scripts from the repository root. Each script accepts optional command-line arguments; defaults point to the organized `data/` and `results/` paths.

### 1. MI-MBF feature selection

```bash
Rscript scripts/01_mi_mbf_feature_selection.R
```

Default output:

- `results/mi_mbf/selected_core_genes.csv`
- `results/mi_mbf/gene_relevance_scores.csv`

Arguments:

```bash
Rscript scripts/01_mi_mbf_feature_selection.R <expression_file> <output_dir> <theta_rel> <theta_cmi> <k_max>
```

### 2. Differential expression

```bash
Rscript scripts/02_differential_expression.R
```

Default output:

- `results/differential_expression/all_differential_expression.csv`
- `results/differential_expression/significant_differential_genes.csv`
- `results/differential_expression/volcano_plot.pdf`

### 3. WGCNA hub-gene analysis

```bash
Rscript scripts/03_wgcna_hub_genes.R
```

Default manuscript parameters:

- soft threshold power: `10`
- minimum module size: `50`
- hub-gene thresholds: `|GS| > 0.5`, `|MM| > 0.5`

### 4. Immune-cell deconvolution with PSO-SVR-style SVR

```bash
Rscript scripts/04_immune_psosvr.R
```

Default output:

- `results/immune_psosvr/immune_cell_proportions.csv`
- `results/immune_psosvr/null_distribution.rds`

### 5. Microbiome differential abundance and diversity

```bash
Rscript scripts/05_microbiome_abundance_diversity.R
```

Default output:

- `results/microbiome/differential_microbiome_abundance.csv`
- `results/microbiome/shannon_diversity.csv`
- `results/microbiome/top_taxa_boxplot.pdf`
- `results/microbiome/shannon_diversity_violin.pdf`

### 6. Somatic mutation and TMB analysis

```bash
Rscript scripts/06_mutation_tmb.R
```

Default output:

- `results/mutation_tmb/merged_mutations.csv`
- `results/mutation_tmb/gene_mutation_counts.csv`
- `results/mutation_tmb/tmb_results.csv`
- `results/mutation_tmb/oncoplot_top_mutated_genes.pdf`

### 7. Multimodal classification

Prepare an integrated feature table at `results/integrated_features.csv` with:

- one row per aligned sample;
- a `sample` column;
- a binary label column named `state` with values `normal` and `tumor`;
- numeric gene, immune-cell, and microbial features.

Then run:

```bash
Rscript scripts/07_multimodal_classification.R
```

Default output:

- `results/classification/classification_metrics.csv`
- `results/classification/confusion_matrix.csv`
- `results/classification/test_predictions.csv`
- `results/classification/roc_curve.pdf`

## Reproducibility notes

- Scripts no longer use local absolute paths such as `/Users/...`.
- Generated figures, R objects, extracted mutation archives, and temporary files are excluded from version control.
- Feature selection and model evaluation should be performed inside training folds for unbiased performance estimation. The standalone scripts provide reproducible building blocks; use the same leakage-control policy when composing cross-validation pipelines.
- TCGA sample labels are inferred from TCGA barcode sample-type codes: `01` for tumor and `10/11` for normal tissue.

## Citation

If you use this code, cite the associated MI-MBF liver cancer biomarker discovery manuscript.
