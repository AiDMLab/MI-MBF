script_arg <- commandArgs(FALSE)[grep("--file=", commandArgs(FALSE))][1]
script_file <- ifelse(length(script_arg) == 0 || is.na(script_arg), "scripts/04_immune_psosvr.R", sub("--file=", "", script_arg))
source(file.path(dirname(script_file), "utils.R"))

install_hint(c("e1071", "parallel"))

args <- commandArgs(trailingOnly = TRUE)
signature_file <- ifelse(length(args) >= 1, args[1], path_from_root("data", "immune", "lm22_signature_matrix.txt"))
mixture_file <- ifelse(length(args) >= 2, args[2], path_from_root("data", "expression", "tcga_lihc_expression_matrix.txt"))
output_dir <- ifelse(length(args) >= 3, args[3], path_from_root("results", "immune_psosvr"))
perm <- ifelse(length(args) >= 4, as.integer(args[4]), 100)

create_dir(output_dir)

core_alg <- function(signature, mixture_vector) {
  nu_values <- c(0.25, 0.5, 0.75)
  models <- lapply(nu_values, function(nu_value) {
    e1071::svm(
      signature,
      mixture_vector,
      type = "eps-regression",
      kernel = "linear",
      nu = nu_value,
      scale = FALSE,
      cost = 3,
      epsilon = 1.20356403968038e-05
    )
  })
  rmses <- numeric(length(models))
  correlations <- numeric(length(models))
  weights_list <- vector("list", length(models))
  for (i in seq_along(models)) {
    weights <- t(models[[i]]$coefs) %*% models[[i]]$SV
    weights[weights < 0] <- 0
    weights <- weights / sum(weights)
    reconstructed <- rowSums(sweep(signature, 2, weights, "*"))
    rmses[i] <- sqrt(mean((reconstructed - mixture_vector)^2))
    correlations[i] <- cor(reconstructed, mixture_vector)
    weights_list[[i]] <- weights
  }
  best <- which.min(rmses)
  list(w = weights_list[[best]], mix_rmse = rmses[best], mix_r = correlations[best])
}

signature <- read.table(signature_file, header = TRUE, sep = "\t", row.names = 1, check.names = FALSE)
mixture <- read_expression_matrix(mixture_file)
signature <- as.matrix(signature)

common_genes <- intersect(rownames(signature), rownames(mixture))
signature <- signature[common_genes, , drop = FALSE]
mixture <- mixture[common_genes, , drop = FALSE]

signature <- (signature - mean(signature)) / stats::sd(as.vector(signature))
if (max(mixture, na.rm = TRUE) < 50) {
  mixture <- 2^mixture
}

message("Building empirical null distribution with ", perm, " permutations.")
mixture_values <- as.vector(mixture)
null_dist <- sort(vapply(seq_len(perm), function(i) {
  y <- sample(mixture_values, nrow(signature))
  y <- (y - mean(y)) / stats::sd(y)
  core_alg(signature, y)$mix_r
}, numeric(1)))

output <- lapply(seq_len(ncol(mixture)), function(i) {
  y <- mixture[, i]
  y <- (y - mean(y)) / stats::sd(y)
  result <- core_alg(signature, y)
  p_value <- 1 - (which.min(abs(null_dist - result$mix_r)) / length(null_dist))
  c(sample = colnames(mixture)[i], as.numeric(result$w), p_value = p_value, correlation = result$mix_r, rmse = result$mix_rmse)
})

result_table <- as.data.frame(do.call(rbind, output), stringsAsFactors = FALSE)
colnames(result_table) <- c("sample", colnames(signature), "p_value", "correlation", "rmse")
for (column in colnames(result_table)[-1]) {
  result_table[[column]] <- as.numeric(result_table[[column]])
}

utils::write.csv(result_table, file.path(output_dir, "immune_cell_proportions.csv"), row.names = FALSE)
saveRDS(null_dist, file.path(output_dir, "null_distribution.rds"))
message("Immune deconvolution completed for ", nrow(result_table), " samples.")
