script_arg <- commandArgs(FALSE)[grep("--file=", commandArgs(FALSE))][1]
script_file <- ifelse(length(script_arg) == 0 || is.na(script_arg), "scripts/03_wgcna_hub_genes.R", sub("--file=", "", script_arg))
source(file.path(dirname(script_file), "utils.R"))

install_hint(c("limma", "WGCNA"))

args <- commandArgs(trailingOnly = TRUE)
expression_file <- ifelse(length(args) >= 1, args[1], path_from_root("data", "expression", "mi_mbf_differential_expression.csv"))
output_dir <- ifelse(length(args) >= 2, args[2], path_from_root("results", "wgcna"))
soft_power <- ifelse(length(args) >= 3, as.numeric(args[3]), 10)
min_module_size <- ifelse(length(args) >= 4, as.integer(args[4]), 50)
gs_cutoff <- ifelse(length(args) >= 5, as.numeric(args[5]), 0.5)
mm_cutoff <- ifelse(length(args) >= 6, as.numeric(args[6]), 0.5)

create_dir(output_dir)
options(stringsAsFactors = FALSE)
WGCNA::allowWGCNAThreads()

rt <- read.csv(expression_file, header = TRUE, check.names = FALSE)
rownames(rt) <- rt[[1]]
expression <- t(as.matrix(rt[, -1, drop = FALSE]))
storage.mode(expression) <- "numeric"
expression <- limma::avereps(expression)
expression <- log2(expression + 1)
expression <- expression[apply(expression, 1, stats::sd) > 0.5, , drop = FALSE]
dat_expr <- t(expression)

group <- sample_type_from_tcga_barcode(rownames(dat_expr))
traits <- data.frame(
  normal = as.integer(group == "normal"),
  tumor = as.integer(group == "tumor"),
  row.names = rownames(dat_expr)
)

gsg <- WGCNA::goodSamplesGenes(dat_expr, verbose = 3)
if (!gsg$allOK) {
  dat_expr <- dat_expr[gsg$goodSamples, gsg$goodGenes, drop = FALSE]
  traits <- traits[rownames(dat_expr), , drop = FALSE]
}

sample_tree <- hclust(dist(dat_expr), method = "average")
pdf(file.path(output_dir, "sample_clustering.pdf"), width = 12, height = 8)
plot(sample_tree, main = "Sample clustering", sub = "", xlab = "", labels = FALSE)
dev.off()

powers <- 1:20
sft <- WGCNA::pickSoftThreshold(dat_expr, powerVector = powers, verbose = 5)
utils::write.csv(sft$fitIndices, file.path(output_dir, "soft_threshold_fit_indices.csv"), row.names = FALSE)

adjacency <- WGCNA::adjacency(dat_expr, power = soft_power)
tom <- WGCNA::TOMsimilarity(adjacency)
diss_tom <- 1 - tom
gene_tree <- hclust(as.dist(diss_tom), method = "average")

dynamic_modules <- WGCNA::cutreeDynamic(
  dendro = gene_tree,
  distM = diss_tom,
  deepSplit = 2,
  pamRespectsDendro = FALSE,
  minClusterSize = min_module_size
)
dynamic_colors <- WGCNA::labels2colors(dynamic_modules)

module_eigengenes <- WGCNA::moduleEigengenes(dat_expr, colors = dynamic_colors)$eigengenes
module_tree <- hclust(as.dist(1 - cor(module_eigengenes)), method = "average")
merge <- WGCNA::mergeCloseModules(dat_expr, dynamic_colors, cutHeight = 0.3, verbose = 3)
module_colors <- merge$colors
module_eigengenes <- merge$newMEs

pdf(file.path(output_dir, "merged_module_dendrogram.pdf"), width = 9, height = 6)
WGCNA::plotDendroAndColors(
  gene_tree,
  cbind(dynamic_colors, module_colors),
  c("Dynamic Tree Cut", "Merged modules"),
  dendroLabels = FALSE,
  hang = 0.03,
  addGuide = TRUE,
  guideHang = 0.05,
  main = "Gene dendrogram and module colors"
)
dev.off()

module_trait_cor <- cor(module_eigengenes, traits, use = "p")
module_trait_p <- WGCNA::corPvalueStudent(module_trait_cor, nrow(dat_expr))
utils::write.csv(module_trait_cor, file.path(output_dir, "module_trait_correlations.csv"))
utils::write.csv(module_trait_p, file.path(output_dir, "module_trait_pvalues.csv"))

gene_module_membership <- as.data.frame(cor(dat_expr, module_eigengenes, use = "p"))
gene_trait_significance <- as.data.frame(cor(dat_expr, traits, use = "p"))
names(gene_module_membership) <- paste0("MM_", sub("^ME", "", names(module_eigengenes)))
names(gene_trait_significance) <- paste0("GS_", names(traits))

gene_info <- data.frame(
  gene = colnames(dat_expr),
  module = module_colors,
  gene_trait_significance,
  gene_module_membership,
  check.names = FALSE
)

target_module <- sub("^ME", "", rownames(module_trait_cor)[which.max(abs(module_trait_cor[, "tumor"]))])
hub_genes <- gene_info[
  gene_info$module == target_module &
    abs(gene_info$GS_tumor) > gs_cutoff &
    abs(gene_info[[paste0("MM_", target_module)]]) > mm_cutoff,
]

utils::write.csv(gene_info, file.path(output_dir, "gene_module_membership_and_significance.csv"), row.names = FALSE)
utils::write.csv(hub_genes, file.path(output_dir, "hub_genes.csv"), row.names = FALSE)

for (module in sort(unique(module_colors))) {
  module_genes <- gene_info$gene[gene_info$module == module]
  writeLines(module_genes, file.path(output_dir, paste0("module_", module, "_genes.txt")))
}

message("Target module: ", target_module, "; hub genes: ", nrow(hub_genes))
