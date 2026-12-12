# Run from the repository root. R scripts share one config and output layout.
args <- commandArgs(trailingOnly = TRUE)
cfg <- yaml::read_yaml(if (length(args)) args[[1]] else "config/pilot_cohort.yaml")
out <- function(...) file.path(cfg$output, ...)
results <- function(...) out("results", ...)
dir.create(results(), recursive = TRUE, showWarnings = FALSE)
meta <- read.csv(out("sample_metadata.csv"), stringsAsFactors = FALSE, colClasses = "character",
                 check.names = FALSE, na.strings = NULL, fileEncoding = "UTF-8")
meta$paired <- as.logical(meta$paired)
stopifnot(!anyDuplicated(meta$gsm), !anyNA(meta$paired), all(meta$pilot_condition %in% c("Tumor","Normal")))
rownames(meta) <- meta$gsm
raw_matrix <- function() {
    f <- out("raw_counts.h5")
    x <- rhdf5::h5read(f, "counts", native = TRUE)
    dimnames(x) <- list(as.vector(rhdf5::h5read(f, "gene_id")), as.vector(rhdf5::h5read(f, "gsm")))
    stopifnot(identical(meta$gsm, colnames(x)), !anyDuplicated(rownames(x)),
              nrow(x) == cfg$expected_genes, is.integer(x), min(x) >= 0L)
    x
}
export <- function(x, name) write.csv(x, results(name), row.names = FALSE, na = "", fileEncoding = "UTF-8")
