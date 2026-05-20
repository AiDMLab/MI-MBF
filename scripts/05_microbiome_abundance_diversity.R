script_arg <- commandArgs(FALSE)[grep("--file=", commandArgs(FALSE))][1]
script_file <- ifelse(length(script_arg) == 0 || is.na(script_arg), "scripts/05_microbiome_abundance_diversity.R", sub("--file=", "", script_arg))
source(file.path(dirname(script_file), "utils.R"))

install_hint(c("dplyr", "tidyr", "tidyselect", "ggplot2", "ggpubr", "vegan"))

args <- commandArgs(trailingOnly = TRUE)
microbiome_file <- ifelse(length(args) >= 1, args[1], path_from_root("data", "microbiome", "tcga_lihc_bacterial_abundance.csv"))
output_dir <- ifelse(length(args) >= 2, args[2], path_from_root("results", "microbiome"))
top_n <- ifelse(length(args) >= 3, as.integer(args[3]), 10)

create_dir(output_dir)

abundance <- read.csv(microbiome_file, header = TRUE, check.names = FALSE)
taxa_columns <- setdiff(colnames(abundance), c("sample", "state"))

test_table <- lapply(taxa_columns, function(taxon) {
  normal <- abundance[abundance$state == "normal", taxon]
  tumor <- abundance[abundance$state == "tumor", taxon]
  test <- stats::wilcox.test(tumor, normal, exact = FALSE)
  data.frame(
    taxon = taxon,
    normal_mean = mean(normal, na.rm = TRUE),
    tumor_mean = mean(tumor, na.rm = TRUE),
    log2_fc = log2((mean(tumor, na.rm = TRUE) + 1e-9) / (mean(normal, na.rm = TRUE) + 1e-9)),
    p_value = test$p.value
  )
})
test_table <- do.call(rbind, test_table)
test_table$q_value <- stats::p.adjust(test_table$p_value, method = "BH")
test_table <- test_table[order(test_table$q_value), ]

utils::write.csv(test_table, file.path(output_dir, "differential_microbiome_abundance.csv"), row.names = FALSE)

top_taxa <- head(test_table$taxon, top_n)
plot_data <- tidyr::pivot_longer(
  abundance[, c("state", top_taxa), drop = FALSE],
  cols = tidyselect::all_of(top_taxa),
  names_to = "taxon",
  values_to = "abundance"
)

pdf(file.path(output_dir, "top_taxa_boxplot.pdf"), width = 12, height = 5)
print(
  ggplot2::ggplot(plot_data, ggplot2::aes(taxon, abundance, fill = state)) +
    ggplot2::geom_boxplot(outlier.shape = NA) +
    ggplot2::theme_bw() +
    ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 45, hjust = 1)) +
    ggplot2::labs(x = "Bacterial taxon", y = "Relative abundance", fill = "Sample type")
)
dev.off()

diversity <- data.frame(
  sample = abundance$sample,
  state = abundance$state,
  shannon = vegan::diversity(abundance[, taxa_columns], index = "shannon")
)
utils::write.csv(diversity, file.path(output_dir, "shannon_diversity.csv"), row.names = FALSE)

pdf(file.path(output_dir, "shannon_diversity_violin.pdf"), width = 4, height = 5)
print(
  ggplot2::ggplot(diversity, ggplot2::aes(state, shannon, fill = state)) +
    ggplot2::geom_violin(alpha = 0.8, trim = TRUE) +
    ggplot2::geom_boxplot(width = 0.12, fill = "white") +
    ggplot2::theme_bw() +
    ggplot2::labs(x = "Sample type", y = "Shannon diversity") +
    ggplot2::theme(legend.position = "none")
)
dev.off()

message("Differential taxa with q < 0.05: ", sum(test_table$q_value < 0.05))
