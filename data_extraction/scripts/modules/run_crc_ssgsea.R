# Calculate one ssGSEA score per Hallmark gene set for each colorectal tumor.
# The score calculation uses pre-alignment tumor counts and applies TMM log-CPM
# with edgeR before scoring with GSVA.
#
# Usage
#   Rscript run_crc_ssgsea.R [INPUT_RDS [OUTPUT_CSV]]
#   In RStudio, source this file and call run_crc_ssgsea().
#   Requires edgeR, GSVA, BiocParallel, and digest.
#
# Inputs and outputs
#   Reads input_data/Models/celligner_crc_1000_input.rds and the MSigDB
#   Hallmark gene sets and Ensembl map in input_data/Models/.msigdb-cache.
#   Writes input_data/Models/outputs/ssgsea_crc_1000/ssgsea_hallmark_crc_1000.csv
#   with a GSM column and 50 Hallmark scores for each of the 1,000 tumors.
#
# Functions
#   msigdb_asset downloads or reuses a cached reference and verifies its checksum.
#   read_hallmark_gene_sets maps Hallmark gene symbols to unambiguous Ensembl IDs.
#   run_crc_ssgsea validates the tumor cohort, normalizes and scores the counts,
#   and writes the CSV consumed by the GDSC2 Hallmark workflow.

ssgsea_module_dir <- local({
  files <- Filter(Negate(is.null), lapply(sys.frames(), function(frame) frame$ofile))
  arg <- grep("^--file=", commandArgs(FALSE), value = TRUE)
  path <- if (length(files)) tail(files, 1L)[[1L]] else sub("^--file=", "", arg[1L])
  if (is.na(path) || path == "-") getwd() else dirname(normalizePath(path, mustWork = TRUE))
})
ssgsea_project_dir <- dirname(dirname(ssgsea_module_dir))
ssgsea_models_dir <- file.path(ssgsea_project_dir, "input_data", "Models")
ssgsea_cache_dir <- file.path(ssgsea_project_dir, "local_rebuild_inputs", "Models")

msigdb_asset <- function(cache, location, filename, sha256) {
  verify <- function(path) {
    bytes <- readBin(path, "raw", n = file.size(path))
    if (digest::digest(bytes, algo = "sha256", serialize = FALSE) != sha256) {
      stop("MSigDB checksum mismatch: ", path)
    }
  }
  path <- file.path(cache, filename)
  if (file.exists(path)) {
    verify(path)
    return(path)
  }
  dir.create(cache, recursive = TRUE, showWarnings = FALSE)
  pending <- tempfile(tmpdir = cache)
  on.exit(unlink(pending), add = TRUE)
  url <- paste("https://data.broadinstitute.org/gsea-msigdb/msigdb", location, filename, sep = "/")
  if (download.file(url, pending, method = "libcurl", mode = "wb", quiet = TRUE) != 0L) {
    stop("Could not download ", url)
  }
  verify(pending)
  if (file.exists(path)) verify(path) else if (!file.rename(pending, path)) {
    stop("Could not cache the verified MSigDB file: ", path)
  }
  path
}

read_hallmark_gene_sets <- function(genes, cache) {
  # Use the same release for the Hallmark symbols and the official Ensembl map.
  gmt <- msigdb_asset(
    cache, "release/2026.2.Hs", "h.all.v2026.2.Hs.symbols.gmt",
    "56bba1300555fb6302844fc8cdca63406eb50fa1a2472ec86468747efb3fb89b"
  )
  chip <- msigdb_asset(
    cache, "annotations/human", "Human_Ensembl_Gene_ID_MSigDB.v2026.2.Hs.chip",
    "0ad1246a70df668afe0f752d8ee2299fba6d849b561b3c5c5d7f47a75cfbe17b"
  )
  records <- strsplit(readLines(gmt, encoding = "UTF-8"), "\t", fixed = TRUE)
  stopifnot(length(records) == 50L, all(lengths(records) >= 3L))
  symbols <- setNames(lapply(records, function(row) unique(row[-c(1L, 2L)])),
                      vapply(records, "[[", character(1L), 1L))
  stopifnot(!anyDuplicated(names(symbols)), all(grepl("^HALLMARK_", names(symbols))))

  annotation <- read.delim(chip, colClasses = "character", check.names = FALSE,
                           quote = "", comment.char = "", fileEncoding = "UTF-8")
  mapping <- unique(data.frame(ensembl = annotation[["Probe Set ID"]],
                               symbol = annotation[["Gene Symbol"]]))
  mapping <- mapping[mapping$ensembl %in% genes &
                       !is.na(mapping$symbol) & nzchar(mapping$symbol), , drop = FALSE]
  # Avoid counting one Hallmark member twice when its identifier is ambiguous.
  one_to_one <- function(x) !duplicated(x) & !duplicated(x, fromLast = TRUE)
  mapping <- mapping[one_to_one(mapping$ensembl) & one_to_one(mapping$symbol), , drop = FALSE]
  ensembl_by_symbol <- setNames(mapping$ensembl, mapping$symbol)
  gene_sets <- lapply(symbols, function(set) unname(na.omit(ensembl_by_symbol[set])))
  stopifnot(all(lengths(gene_sets) > 0L), all(lengths(gene_sets) < length(genes)))
  coverage <- lengths(gene_sets) / lengths(symbols)
  message(sprintf("Mapped all %d Hallmark sets from MSigDB 2026.2.Hs (%.1f%% to %.1f%% coverage per set).",
                  length(gene_sets), 100 * min(coverage), 100 * max(coverage)))
  gene_sets
}

run_crc_ssgsea <- function(
    input_rds = file.path(ssgsea_models_dir, "celligner_crc_1000_input.rds"),
    output_csv = file.path(ssgsea_models_dir, "outputs", "ssgsea_crc_1000",
                           "ssgsea_hallmark_crc_1000.csv")) {
  old_libs <- .libPaths()
  on.exit(.libPaths(old_libs), add = TRUE)
  .libPaths(c(file.path(ssgsea_cache_dir, ".celligner-library"), old_libs))
  packages <- c("edgeR", "GSVA", "BiocParallel", "digest")
  missing <- packages[!vapply(packages, requireNamespace, logical(1L), quietly = TRUE)]
  if (length(missing)) stop("Install the required packages: ", paste(missing, collapse = ", "))
  if (identical(normalizePath(input_rds, mustWork = TRUE),
                normalizePath(output_csv, mustWork = FALSE))) {
    stop("Choose an output path distinct from the input RDS.")
  }

  cohort <- readRDS(input_rds)
  counts <- cohort$tumor_counts
  genes <- cohort$genes
  gsm <- cohort$samples$gsm
  stopifnot(is.matrix(counts), is.numeric(counts), identical(dim(counts), c(1000L, 19363L)),
            identical(colnames(counts), genes), identical(rownames(counts), gsm),
            !anyNA(gsm), !anyDuplicated(gsm), all(grepl("^GSM[0-9]+$", gsm)),
            !anyNA(genes), !anyDuplicated(genes), all(grepl("^ENSG[0-9]+$", genes)),
            all(is.finite(counts)), all(counts >= 0), all(rowSums(counts) > 0))
  gene_sets <- read_hallmark_gene_sets(genes, file.path(ssgsea_models_dir, ".msigdb-cache"))

  message("Computing tumor TMM log-CPM across all 19,363 pre-alignment genes.")
  dge <- edgeR::normLibSizes(edgeR::DGEList(counts = t(counts)), method = "TMM")
  log_cpm <- edgeR::cpm(dge, log = TRUE, prior.count = 2)
  stopifnot(identical(rownames(log_cpm), genes), identical(colnames(log_cpm), gsm))
  params <- GSVA::ssgseaParam(log_cpm, gene_sets, alpha = 0.25, normalize = TRUE,
                              checkNA = "yes", use = "all.obs")
  scores <- GSVA::gsva(params, BPPARAM = BiocParallel::SerialParam(), verbose = TRUE)
  stopifnot(identical(dim(scores), c(50L, 1000L)), identical(colnames(scores), gsm),
            setequal(rownames(scores), names(gene_sets)), all(is.finite(scores)))
  output <- data.frame(gsm = gsm, t(scores[names(gene_sets), , drop = FALSE]), check.names = FALSE)

  dir.create(dirname(output_csv), recursive = TRUE, showWarnings = FALSE)
  pending <- tempfile(tmpdir = dirname(output_csv), fileext = ".csv")
  on.exit(unlink(pending), add = TRUE)
  write.csv(output, pending, row.names = FALSE, fileEncoding = "UTF-8")
  if (!file.rename(pending, output_csv)) stop("Could not save the Hallmark scores to ", output_csv)
  message(sprintf("Saved %d tumors and %d Hallmark scores per tumor to %s",
                  nrow(output), ncol(output) - 1L, output_csv))
  invisible(output)
}

if (sys.nframe() == 0L) {
  args <- commandArgs(trailingOnly = TRUE)
  if (length(args) > 2L) stop("Usage: Rscript run_crc_ssgsea.R [INPUT_RDS [OUTPUT_CSV]]")
  names(args) <- c("input_rds", "output_csv")[seq_along(args)]
  do.call(run_crc_ssgsea, as.list(args))
}
