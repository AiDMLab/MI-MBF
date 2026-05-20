repo_root <- function() {
  args <- commandArgs(trailingOnly = FALSE)
  file_arg <- "--file="
  script_path <- sub(file_arg, "", args[grepl(file_arg, args)])
  if (length(script_path) > 0) {
    return(normalizePath(file.path(dirname(script_path), ".."), mustWork = FALSE))
  }
  normalizePath(".", mustWork = FALSE)
}

path_from_root <- function(...) {
  file.path(repo_root(), ...)
}

create_dir <- function(path) {
  if (!dir.exists(path)) {
    dir.create(path, recursive = TRUE, showWarnings = FALSE)
  }
  invisible(path)
}

read_expression_matrix <- function(path) {
  expression <- read.table(
    path,
    header = TRUE,
    sep = "\t",
    row.names = 1,
    check.names = FALSE,
    quote = "",
    comment.char = ""
  )
  as.matrix(expression)
}

sample_type_from_tcga_barcode <- function(barcodes) {
  sample_code <- substr(barcodes, 14, 15)
  ifelse(sample_code %in% c("10", "11"), "normal", "tumor")
}

install_hint <- function(packages) {
  missing <- packages[!vapply(packages, requireNamespace, logical(1), quietly = TRUE)]
  if (length(missing) > 0) {
    stop(
      "Missing R package(s): ", paste(missing, collapse = ", "),
      "\nInstall them before running this script.",
      call. = FALSE
    )
  }
}

write_table <- function(x, path, ...) {
  create_dir(dirname(path))
  utils::write.table(x, file = path, sep = "\t", quote = FALSE, ...)
}
