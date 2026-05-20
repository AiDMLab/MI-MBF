# Data layout

This directory contains the manuscript input data used by the R scripts.

## Files

- `expression/tcga_lihc_expression_matrix.txt`: TCGA-LIHC expression matrix used for immune deconvolution and MI-MBF feature filtering.
- `expression/mi_mbf_differential_expression.csv`: expression table used for differential expression and WGCNA analyses.
- `immune/lm22_signature_matrix.txt`: LM22 immune-cell signature matrix.
- `microbiome/tcga_lihc_bacterial_abundance.csv`: sample-level tissue microbial abundance matrix.
- `mutation/tcga_lihc_maf_archive.tar.gz`: compressed TCGA-LIHC somatic mutation MAF archive.

## Notes

- Raw TCGA data should be downloaded from the GDC/TCGA portal according to the manuscript cohort definition.
- Generated outputs belong in `results/`, not under `data/`.
- If sharing the repository publicly, verify that all bundled data comply with the relevant TCGA/GDC data-use terms.
