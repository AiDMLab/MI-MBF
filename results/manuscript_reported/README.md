# Manuscript-reported results

This directory stores only results explicitly reported in the MI-MBF manuscript and therefore consistent with the paper conclusions.

These files are not fresh reruns from the current local matrices. Some current local inputs are reduced/intermediate datasets, so rerunning the full workflow may produce outputs that differ from the submitted manuscript. To avoid mixing inconsistent results into the GitHub release, only manuscript-consistent summary tables are included here.

## Included files

- `feature_selection_summary.csv`: reported MI-MBF reduction from 43,871 genes to 17,120 core genes.
- `wgcna_module_summary.csv`: reported WGCNA module sizes and module-trait correlations.
- `wgcna_hub_gene_summary.csv`: reported WGCNA parameters and 31 hub-gene result.
- `immune_differential_cells.csv`: reported significantly different immune cell types.
- `microbiome_differential_taxa.csv`: reported significantly different microbial taxa.
- `multimodal_classification_recall.csv`: reported recall values for multimodal feature combinations.
- `mutation_summary.csv`: reported mutation/TMB conclusions.
- `classification_summary.csv`: reported core-gene AUC and integrated-panel recall.
