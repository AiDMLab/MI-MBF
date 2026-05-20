script_arg <- commandArgs(FALSE)[grep("--file=", commandArgs(FALSE))][1]
script_file <- ifelse(length(script_arg) == 0 || is.na(script_arg), "scripts/02_differential_expression.R", sub("--file=", "", script_arg))
source(file.path(dirname(script_file), "utils.R"))

install_hint(c("edgeR", "limma", "pheatmap", "ggplot2"))

args <- commandArgs(trailingOnly = TRUE)
expression_file <- ifelse(length(args) >= 1, args[1], path_from_root("data", "expression", "mi_mbf_differential_expression.csv"))
output_dir <- ifelse(length(args) >= 2, args[2], path_from_root("results", "differential_expression"))
logfc_cutoff <- ifelse(length(args) >= 3, as.numeric(args[3]), 1)
fdr_cutoff <- ifelse(length(args) >= 4, as.numeric(args[4]), 0.05)

create_dir(output_dir)

rt <- read.csv(expression_file, header = TRUE, check.names = FALSE)
rownames(rt) <- rt[[1]]
expression <- t(as.matrix(rt[, -1, drop = FALSE]))
storage.mode(expression) <- "numeric"
expression <- limma::avereps(expression)
expression <- expression[rowMeans(expression) > 0, , drop = FALSE]

group <- factor(sample_type_from_tcga_barcode(colnames(expression)), levels = c("normal", "tumor"))
keep_samples <- !is.na(group)
expression <- expression[, keep_samples, drop = FALSE]
group <- droplevels(group[keep_samples])

dge <- edgeR::DGEList(counts = expression)
keep <- rowMeans(edgeR::cpm(dge)) > 1
dge <- dge[keep, , keep.lib.sizes = FALSE]
dge <- edgeR::calcNormFactors(dge)
log_cpm <- edgeR::cpm(dge, log = TRUE, prior.count = 3)

design <- stats::model.matrix(~ 0 + group)
colnames(design) <- levels(group)
fit <- limma::lmFit(log_cpm, design)
contrast <- limma::makeContrasts(tumor - normal, levels = design)
fit2 <- limma::eBayes(limma::contrasts.fit(fit, contrast), trend = TRUE)

all_diff <- limma::topTable(fit2, adjust = "fdr", number = Inf)
all_diff$gene <- rownames(all_diff)
significant <- all_diff[abs(all_diff$logFC) > logfc_cutoff & all_diff$adj.P.Val < fdr_cutoff, ]

utils::write.csv(all_diff, file.path(output_dir, "all_differential_expression.csv"), row.names = FALSE)
utils::write.csv(significant, file.path(output_dir, "significant_differential_genes.csv"), row.names = FALSE)

pdf(file.path(output_dir, "volcano_plot.pdf"), width = 5.5, height = 5)
all_diff$significance <- ifelse(
  all_diff$adj.P.Val < fdr_cutoff & abs(all_diff$logFC) > logfc_cutoff,
  ifelse(all_diff$logFC > logfc_cutoff, "Up", "Down"),
  "Not significant"
)
print(
  ggplot2::ggplot(all_diff, ggplot2::aes(logFC, -log10(adj.P.Val), color = significance)) +
    ggplot2::geom_point(size = 0.8) +
    ggplot2::scale_color_manual(values = c("Down" = "forestgreen", "Not significant" = "grey40", "Up" = "red3")) +
    ggplot2::theme_bw() +
    ggplot2::labs(x = "log2 fold change", y = "-log10 adjusted P-value", color = "")
)
dev.off()

message("Significant genes: ", nrow(significant))
