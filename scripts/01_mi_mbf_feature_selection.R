`%||%` <- function(x, y) if (length(x) == 0 || is.na(x)) y else x
script_file <- sub("--file=", "", commandArgs(FALSE)[grep("--file=", commandArgs(FALSE))][1] %||% "scripts/01_mi_mbf_feature_selection.R")
source(file.path(dirname(script_file), "utils.R"))

install_hint(c("infotheo"))

args <- commandArgs(trailingOnly = TRUE)
expression_file <- args[1] %||% path_from_root("data", "expression", "tcga_lihc_expression_matrix.txt")
output_dir <- args[2] %||% path_from_root("results", "mi_mbf")
theta_rel <- as.numeric(args[3] %||% "0")
theta_cmi <- as.numeric(args[4] %||% "0.001")
k_max <- as.integer(args[5] %||% "17120")

create_dir(output_dir)

expression <- read_expression_matrix(expression_file)
labels <- factor(sample_type_from_tcga_barcode(colnames(expression)), levels = c("normal", "tumor"))
valid_samples <- !is.na(labels)
expression <- expression[, valid_samples, drop = FALSE]
labels <- droplevels(labels[valid_samples])

message("Samples: ", ncol(expression), "; genes: ", nrow(expression))

discretize_gene <- function(values) {
  breaks <- unique(stats::quantile(values, probs = seq(0, 1, length.out = 4), na.rm = TRUE))
  if (length(breaks) < 3) {
    return(factor(rep("constant", length(values))))
  }
  cut(values, breaks = breaks, include.lowest = TRUE, labels = FALSE)
}

message("Discretizing expression matrix for mutual information.")
disc_expression <- t(apply(expression, 1, discretize_gene))
disc_labels <- as.integer(labels)

message("Computing relevance I(X;Y).")
relevance <- vapply(seq_len(nrow(disc_expression)), function(i) {
  infotheo::mutinformation(disc_expression[i, ], disc_labels)
}, numeric(1))
names(relevance) <- rownames(expression)

ranked_genes <- names(sort(relevance, decreasing = TRUE))
ranked_genes <- ranked_genes[relevance[ranked_genes] > theta_rel]

selected <- character()
selected_disc <- list()

conditional_mi <- function(candidate_feature, selected_feature, y) {
  split_values <- split(seq_along(y), y)
  weighted <- vapply(split_values, function(idx) {
    if (length(unique(candidate_feature[idx])) < 2 || length(unique(selected_feature[idx])) < 2) {
      return(0)
    }
    (length(idx) / length(y)) * infotheo::mutinformation(candidate_feature[idx], selected_feature[idx])
  }, numeric(1))
  sum(weighted)
}

message("Running MI-MBF redundancy filtering.")
for (gene in ranked_genes) {
  candidate <- disc_expression[gene, ]
  redundant <- FALSE
  if (length(selected_disc) > 0) {
    cmi_values <- vapply(
      selected_disc,
      function(selected_feature) conditional_mi(candidate, selected_feature, disc_labels),
      numeric(1)
    )
    redundant <- any(cmi_values < theta_cmi)
  }
  if (!redundant) {
    selected <- c(selected, gene)
    selected_disc[[gene]] <- candidate
  }
  if (length(selected) >= k_max) {
    break
  }
}

selected_table <- data.frame(
  gene = selected,
  mutual_information = relevance[selected],
  stringsAsFactors = FALSE
)

utils::write.csv(selected_table, file.path(output_dir, "selected_core_genes.csv"), row.names = FALSE)
utils::write.csv(
  data.frame(gene = names(relevance), mutual_information = relevance, stringsAsFactors = FALSE),
  file.path(output_dir, "gene_relevance_scores.csv"),
  row.names = FALSE
)

message("Selected core genes: ", length(selected))
