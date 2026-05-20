script_arg <- commandArgs(FALSE)[grep("--file=", commandArgs(FALSE))][1]
script_file <- ifelse(length(script_arg) == 0 || is.na(script_arg), "scripts/06_mutation_tmb.R", sub("--file=", "", script_arg))
source(file.path(dirname(script_file), "utils.R"))

install_hint(c("maftools", "dplyr"))

args <- commandArgs(trailingOnly = TRUE)
maf_archive <- ifelse(length(args) >= 1, args[1], path_from_root("data", "mutation", "tcga_lihc_maf_archive.tar.gz"))
output_dir <- ifelse(length(args) >= 2, args[2], path_from_root("results", "mutation_tmb"))
top_n <- ifelse(length(args) >= 3, as.integer(args[3]), 30)

create_dir(output_dir)
extract_dir <- file.path(output_dir, "maf_archive_extracted")
create_dir(extract_dir)
utils::untar(maf_archive, exdir = extract_dir)

maf_files <- list.files(extract_dir, pattern = "\\.maf\\.gz$", recursive = TRUE, full.names = TRUE)
all_mut <- do.call(rbind, lapply(maf_files, function(path) {
  read.delim(path, skip = 7, header = TRUE, fill = TRUE, sep = "\t")
}))
utils::write.csv(all_mut, file.path(output_dir, "merged_mutations.csv"), row.names = FALSE)

maf_object <- maftools::read.maf(maf = all_mut)
mutation_data <- maf_object@data |>
  dplyr::select(Hugo_Symbol, Variant_Classification, Tumor_Sample_Barcode) |>
  dplyr::mutate(Tumor_Sample_Barcode = substr(Tumor_Sample_Barcode, 1, 12))

gene_count <- mutation_data |>
  dplyr::distinct(Hugo_Symbol, Tumor_Sample_Barcode) |>
  dplyr::count(Hugo_Symbol, name = "mutated_sample_count") |>
  dplyr::arrange(dplyr::desc(mutated_sample_count))
utils::write.csv(gene_count, file.path(output_dir, "gene_mutation_counts.csv"), row.names = FALSE)

pdf(file.path(output_dir, "oncoplot_top_mutated_genes.pdf"), width = 8, height = 6)
maftools::oncoplot(maf = maf_object, top = top_n, fontSize = 0.6, showTumorSampleBarcodes = FALSE)
dev.off()

tmb_table <- maftools::tmb(maf = maf_object, logScale = FALSE)
utils::write.csv(tmb_table, file.path(output_dir, "tmb_results.csv"), row.names = FALSE)

message("Processed MAF files: ", length(maf_files))
