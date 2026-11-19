# Run with Rscript run_celligner_logcpm.R, or source this file in RStudio and
# call run_celligner_logcpm(). Pass sample_ids to use a reviewed list of GSMs.
# The default pilot uses bulk colorectal tumor tissue from GSE50760 and GSE104836.
# To align a prepared cohort, pass its RDS path as input_rds in RStudio or as
# the first argument after the script name in Rscript. An output path is optional.
# Uses Bioconductor rhdf5, edgeR, limma, batchelor, and BiocParallel, plus
# Seurat, SeuratObject, Matrix, FNN, magrittr, dplyr, and digest from CRAN.

celligner_models_dir <- local({
  files <- Filter(Negate(is.null), lapply(sys.frames(), function(frame) frame$ofile))
  arg <- grep("^--file=", commandArgs(FALSE), value = TRUE)
  path <- if (length(files)) tail(files, 1L)[[1L]] else sub("^--file=", "", arg[1L])
  script_dir <- if (is.na(path) || path == "-") getwd() else dirname(normalizePath(path, mustWork = TRUE))
  file.path(dirname(dirname(script_dir)), "data_load_raw", "Models")
})

read_archs4_pilot <- function(path, sample_ids) {
  sample_field <- function(name) {
    as.character(rhdf5::h5read(path, paste0("/meta/samples/", name)))
  }
  samples <- data.frame(
    gsm = sample_field("geo_accession"),
    study = sample_field("series_id"),
    title = sample_field("title"),
    tissue = sample_field("source_name_ch1"),
    characteristics = sample_field("characteristics_ch1"),
    library_strategy = sample_field("library_strategy")
  )
  stopifnot(!anyNA(samples$gsm), !anyDuplicated(samples$gsm))
  if (is.null(sample_ids)) {
    primary <- grepl("\\bGSE50760\\b", samples$study) &
      tolower(trimws(samples$tissue)) == "primary colorectal cancer"
    cancer <- grepl("\\bGSE104836\\b", samples$study) &
      grepl("(^|,)\\s*tissue:\\s*colon cancer tissue\\s*(,|$)",
            samples$characteristics, ignore.case = TRUE)
    rows <- which((primary | cancer) & samples$library_strategy == "RNA-Seq")
    if (length(rows) != 27L || sum(primary[rows]) != 18L) {
      stop("The default two-study sample selection differs from the verified 18 + 9 tumor samples.")
    }
  } else {
    rows <- match(sample_ids, samples$gsm)
    if (anyNA(rows) || anyDuplicated(rows)) stop("Provide unique GSM accessions present in the H5.")
  }
  if (length(rows) < 15L || length(rows) > 150L) stop("Use 15 to 150 reviewed tumor samples for this pilot.")

  genes <- data.frame(
    ensembl = as.character(rhdf5::h5read(path, "/meta/genes/ensembl_gene")),
    biotype = as.character(rhdf5::h5read(path, "/meta/genes/biotype"))
  )
  sorted_rows <- sort(rows)
  # Read all genes for just the selected samples. rhdf5 sees this file as samples x genes.
  counts <- rhdf5::h5read(path, "/data/expression",
                         index = list(sorted_rows, seq_len(nrow(genes))), bit64conversion = "double")
  stopifnot(identical(dim(counts), c(length(rows), nrow(genes))))
  counts <- t(counts[match(rows, sorted_rows), , drop = FALSE])
  colnames(counts) <- samples$gsm[rows]
  list(counts = counts, genes = genes, samples = samples[rows, , drop = FALSE])
}

read_rsem_pilot <- function(path, metadata_path) {
  header <- read.csv(path, header = FALSE, nrows = 4L, colClasses = "character", fileEncoding = "UTF-8-BOM")
  if (!identical(header[1:3, 1L], c("model_id", "model_name", "data_source")) ||
      !identical(as.character(unlist(header[4L, 1:3])), c("gene_symbol", "ensembl_gene_id", "gene_id"))) {
    stop("Unexpected RSEM expected-counts file headers.")
  }
  ids <- as.character(unlist(header[1L, -(1:3)]))
  metadata <- read.csv(metadata_path, colClasses = "character", na.strings = c("", "NA"), fileEncoding = "UTF-8-BOM")
  indices <- match(ids, metadata$sanger_model_id)
  if (anyNA(indices) || anyDuplicated(ids) || anyDuplicated(metadata$sanger_model_id)) {
    stop("The RSEM model IDs do not match the metadata one-to-one.")
  }
  metadata <- metadata[indices, , drop = FALSE]
  kept <- which(metadata$depmap_model_id != "ACH-000467")
  stopifnot(length(kept) == 60L, !anyNA(metadata$depmap_model_id),
            !anyDuplicated(metadata$depmap_model_id),
            sum(metadata$depmap_model_id == "ACH-000467") == 1L)
  tab <- read.csv(path, header = FALSE, skip = 4L, na.strings = c("", "NA"), fileEncoding = "UTF-8-BOM",
                  colClasses = c(rep("character", 3L), rep("numeric", length(ids))))
  counts <- as.matrix(tab[, kept + 3L, drop = FALSE])
  colnames(counts) <- ids[kept]
  list(counts = counts, ensembl = tab[[2L]], samples = data.frame(
    sanger_model_id = ids[kept],
    depmap_model_id = metadata$depmap_model_id[kept],
    model_name = metadata$model_name[kept],
    rna_source = as.character(unlist(header[3L, kept + 3L]))
  ))
}

normalize_pilot <- function(tumor, lines, max_genes) {
  unique_ensg <- function(ids) {
    !is.na(ids) & grepl("^ENSG[0-9]+$", ids) & !duplicated(ids) & !duplicated(ids, fromLast = TRUE)
  }
  tumor_id <- sub("\\.[0-9]+$", "", tumor$genes$ensembl)
  line_id <- sub("\\.[0-9]+$", "", lines$ensembl)
  shared <- intersect(tumor_id[unique_ensg(tumor_id) & tumor$genes$biotype == "protein_coding"],
                      line_id[unique_ensg(line_id)])
  t_counts <- tumor$counts[match(shared, tumor_id), , drop = FALSE]
  l_counts <- lines$counts[match(shared, line_id), , drop = FALSE]
  complete <- rowSums(is.finite(t_counts)) == ncol(t_counts) &
    rowSums(is.finite(l_counts)) == ncol(l_counts)
  t_counts <- t_counts[complete, , drop = FALSE]
  l_counts <- l_counts[complete, , drop = FALSE]
  rownames(t_counts) <- rownames(l_counts) <- shared[complete]
  if (!nrow(t_counts) || any(t_counts < 0) || any(l_counts < 0) ||
      any(colSums(t_counts) <= 0) || any(colSums(l_counts) <= 0)) {
    stop("The shared genes must have finite, nonnegative counts and positive library sizes.")
  }

  # Estimate TMM separately within each domain, using the same shared gene universe.
  # Keep fractional RSEM expected counts. Keep the effective library sizes for audit.
  t_dge <- edgeR::normLibSizes(edgeR::DGEList(t_counts), method = "TMM")
  l_dge <- edgeR::normLibSizes(edgeR::DGEList(l_counts), method = "TMM")
  expressed <- rowSums(edgeR::cpm(t_dge) >= 1) >= ceiling(ncol(t_counts) * 0.1) &
    rowSums(edgeR::cpm(l_dge) >= 1) >= ceiling(ncol(l_counts) * 0.1)
  t_log <- edgeR::cpm(t_dge, log = TRUE, prior.count = 2)
  l_log <- edgeR::cpm(l_dge, log = TRUE, prior.count = 2)
  # Bound Celligner's dense gene-by-gene covariance calculation on a laptop.
  variability <- sqrt(apply(t_log, 1L, var) * apply(l_log, 1L, var))
  ranked <- order(-variability, rownames(t_log))
  keep <- head(ranked[expressed[ranked] & variability[ranked] > 0], max_genes)
  if (length(keep) < 100L) stop("Fewer than 100 expressed and variable genes remain in the pilot.")
  list(
    tumor = t(t_log[keep, , drop = FALSE]),
    cell_line = t(l_log[keep, , drop = FALSE]),
    tumor_counts = t_counts[keep, , drop = FALSE],
    cell_line_counts = l_counts[keep, , drop = FALSE],
    libraries = list(tumor = t_dge$samples, cell_line = l_dge$samples),
    genes_complete = sum(complete),
    genes_expressed = sum(expressed & variability > 0)
  )
}

load_broad_celligner <- function(dir) {
  release <- "v1.0.1"
  url <- paste0("https://raw.githubusercontent.com/broadinstitute/Celligner_ms/",
                release, "/src/Celligner_helpers.R")
  hash <- "adbe590dc095185caa9ab8c024f03f6ebf90c2bd10d5007f7cbae53f9f43d8e1"
  dir.create(dir, showWarnings = FALSE, recursive = TRUE)
  file <- file.path(dir, paste0("Celligner_helpers-", release, ".R"))
  source_bytes <- function(path) {
    bytes <- readBin(path, what = "raw", n = file.size(path))
    if (digest::digest(bytes, "sha256", serialize = FALSE) != hash) {
      stop("Unexpected checksum for the Celligner helper: ", path)
    }
    bytes
  }
  if (!file.exists(file)) {
    pending <- tempfile(tmpdir = dir)
    on.exit(unlink(pending), add = TRUE)
    download.file(url, pending, mode = "wb", quiet = TRUE)
    verified <- source_bytes(pending)
    if (!file.rename(pending, file)) {
      stop("Could not cache the verified Celligner helper file.")
    }
  } else {
    verified <- source_bytes(file)
  }

  # Load Broad's alignment helpers without the manuscript's plotting dependencies.
  functions <- c("run_cPCA_analysis", "modified_mnnCorrect", ".average_correction",
                 ".center_along_batch_vector", ".tricube_weighted_correction", ".compute_tricube_average")
  upstream <- new.env(parent = baseenv())
  upstream$`%>%` <- magrittr::`%>%`
  upstream$cov <- stats::cov
  for (expression in parse(text = rawToChar(verified))) {
    if (is.call(expression) && identical(expression[[1L]], quote(`<-`)) &&
        is.symbol(expression[[2L]]) && as.character(expression[[2L]]) %in% functions) {
      eval(expression, envir = upstream)
    }
  }
  stopifnot(all(vapply(functions, exists, logical(1L), envir = upstream, inherits = FALSE)))
  # Preserve the matrix shape for single-sample clusters in the small pilot.
  upstream$get_cluster_averages <- function(mat, cluster_df) {
    groups <- cluster_df$seurat_clusters
    means <- lapply(levels(groups), function(group) colMeans(mat[groups == group, , drop = FALSE]))
    do.call(rbind, setNames(means, levels(groups)))
  }
  list(functions = upstream, release = release)
}

cluster_pilot <- function(x, counts, resolution) {
  assay <- SeuratObject::CreateAssay5Object(
    counts = Matrix::Matrix(counts, sparse = TRUE), data = Matrix::Matrix(t(x), sparse = TRUE)
  )
  object <- SeuratObject::CreateSeuratObject(counts = assay)
  npcs <- min(20L, nrow(x) - 2L)
  object <- Seurat::ScaleData(object, features = colnames(x), do.scale = FALSE, verbose = FALSE)
  object <- Seurat::RunPCA(object, features = colnames(x), npcs = npcs, verbose = FALSE)
  object <- Seurat::FindNeighbors(object, dims = seq_len(npcs), k.param = min(15L, floor(nrow(x) / 2L)),
                                  verbose = FALSE)
  object <- Seurat::FindClusters(object, resolution = resolution, random.seed = 17L, verbose = FALSE)
  clusters <- droplevels(factor(SeuratObject::Idents(object)[rownames(x)]))
  data.frame(seurat_clusters = clusters, row.names = rownames(x))
}

rank_cluster_genes <- function(express, clusters) {
  if (nlevels(clusters) < 2L) return(setNames(rep(Inf, ncol(express)), colnames(express)))
  design <- model.matrix(~clusters)
  fit <- limma::eBayes(limma::lmFit(t(express), design), trend = TRUE)
  test <- limma::topTable(fit, coef = seq.int(2L, ncol(design)), number = Inf, sort.by = "none")
  stat <- if (ncol(design) == 2L) abs(test$t) else test$F
  setNames(rank(-stat, na.last = "keep"), rownames(test))[colnames(express)]
}

read_prepared_celligner_counts <- function(path) {
  cohort <- readRDS(path)
  genes <- cohort$genes
  stopifnot(is.character(genes), !anyNA(genes), !anyDuplicated(genes),
            is.matrix(cohort$tumor_counts), is.numeric(cohort$tumor_counts),
            is.matrix(cohort$cell_line_counts), is.numeric(cohort$cell_line_counts),
            identical(colnames(cohort$tumor_counts), genes),
            identical(colnames(cohort$cell_line_counts), genes),
            identical(rownames(cohort$tumor_counts), cohort$samples$gsm),
            identical(rownames(cohort$cell_line_counts), cohort$cell_lines$sanger_model_id),
            nrow(cohort$tumor_counts) >= 15L, nrow(cohort$cell_line_counts) >= 15L,
            all(is.finite(cohort$tumor_counts)), all(is.finite(cohort$cell_line_counts)))
  cohort$samples$study <- cohort$samples$gse
  list(tumor = list(counts = t(cohort$tumor_counts), samples = cohort$samples,
                    genes = data.frame(ensembl = genes, biotype = "protein_coding")),
       lines = list(counts = t(cohort$cell_line_counts), samples = cohort$cell_lines,
                    ensembl = genes),
       input_files = c(counts_rds = path, cohort$input_files))
}

run_celligner_logcpm <- function(sample_ids = NULL, max_genes = 2500L,
                                 output_file = NULL, input_rds = NULL) {
  if (!is.null(input_rds) && !is.null(sample_ids)) stop("Use input_rds or sample_ids.")
  if (is.null(output_file)) {
    output_name <- if (is.null(input_rds)) "celligner_logcpm_pilot.rds" else
      paste0(sub("_input$", "", tools::file_path_sans_ext(basename(input_rds))), "_logcpm.rds")
    output_file <- file.path(celligner_models_dir, output_name)
  }
  if (!is.null(input_rds) && file.exists(output_file)) {
    stop("Output already exists. Choose a new output_file: ", output_file)
  }
  local_library <- file.path(celligner_models_dir, ".celligner-library")
  old_libs <- .libPaths()
  on.exit(.libPaths(old_libs), add = TRUE)
  .libPaths(c(local_library, old_libs))
  packages <- c("rhdf5", "edgeR", "limma", "Seurat", "SeuratObject", "Matrix", "batchelor",
                "BiocParallel", "FNN", "magrittr", "dplyr", "digest")
  missing <- packages[!vapply(packages, requireNamespace, logical(1L), quietly = TRUE)]
  if (length(missing)) stop("Install the required R packages: ", paste(missing, collapse = ", "))
  stopifnot(length(max_genes) == 1L, is.finite(max_genes), max_genes == floor(max_genes),
            max_genes >= 100L, max_genes <= 4000L)

  broad <- load_broad_celligner(file.path(celligner_models_dir, ".celligner-source"))
  if (is.null(input_rds)) {
    raw <- dirname(celligner_models_dir)
    h5 <- file.path(raw, "ARCHS4", "colorectal_selected_with_verified_studies.h5")
    input <- file.path(raw, "cell_line_inputs")
    rsem <- file.path(input, "crc_rsem_expected_counts_61_drug_screen_models.csv")
    metadata <- file.path(input, "crc_61_model_metadata.csv")
    message("Reading the H5 sample subset and the 60 cell-line count profiles")
    tumors <- read_archs4_pilot(h5, sample_ids)
    lines <- read_rsem_pilot(rsem, metadata)
    input_files <- c(h5 = h5, rsem_counts = rsem, model_metadata = metadata)
  } else {
    input_rds <- normalizePath(input_rds, winslash = "/", mustWork = TRUE)
    message("Reading the prepared tumor and cell-line counts from ", input_rds)
    prepared <- read_prepared_celligner_counts(input_rds)
    tumors <- prepared$tumor
    lines <- prepared$lines
    input_files <- prepared$input_files
  }
  message("Calculating TMM log-CPM separately for tumors and cell lines")
  normalized <- normalize_pilot(tumors, lines, max_genes)
  target <- normalized$tumor
  ref <- normalized$cell_line
  message(sprintf("Selected %d tumor profiles and %d cell lines across %d genes for alignment",
                  nrow(target), nrow(ref), ncol(target)))

  resolution <- 0.5
  message("Clustering tumor samples and cell lines to select MNN anchor genes")
  target_clusters <- cluster_pilot(target, normalized$tumor_counts, resolution)
  ref_clusters <- cluster_pilot(ref, normalized$cell_line_counts, resolution)
  ranks <- pmin(rank_cluster_genes(target, target_clusters$seurat_clusters),
                rank_cluster_genes(ref, ref_clusters$seurat_clusters), na.rm = TRUE)
  anchor_genes <- colnames(target)[which(ranks <= 1000L)]
  if (length(anchor_genes) < 4L) stop("Clustering did not yield enough differentially expressed genes for MNN anchors.")
  message("Running Celligner contrastive PCA and mutual-nearest-neighbor correction")
  centered <- function(x) scale(x, center = TRUE, scale = FALSE)
  cpca <- broad$functions$run_cPCA_analysis(
    centered(target), centered(ref), target_clusters, ref_clusters, pc_dims = NULL
  )
  directions <- cpca$vectors[, 1:4, drop = FALSE]
  rownames(directions) <- colnames(target)
  correction_basis <- qr(directions)
  target_residual <- t(qr.resid(correction_basis, t(target)))
  ref_residual <- t(qr.resid(correction_basis, t(ref)))
  k_tumor <- min(15L, floor(nrow(target) / 3L))
  k_cell_line <- 5L
  aligned <- broad$functions$modified_mnnCorrect(
    ref_residual, target_residual, k1 = k_tumor, k2 = k_cell_line, subset_genes = anchor_genes
  )
  stopifnot(nrow(aligned$pairs) > 0L, identical(dimnames(aligned$corrected), dimnames(target)),
            identical(dimnames(ref_residual), dimnames(ref)), all(is.finite(aligned$corrected)),
            all(is.finite(ref_residual)))

  result <- list(
    settings = list(celligner_release = broad$release, normalization = "TMM log-CPM within each domain",
                    prior_count = 2, max_genes = max_genes, cluster_resolution = resolution,
                    removed_cpcs = 4L, k_tumor = k_tumor, k_cell_line = k_cell_line),
    input_files = input_files,
    genes = colnames(target), anchor_genes = anchor_genes,
    genes_complete = normalized$genes_complete, genes_expressed = normalized$genes_expressed,
    samples = list(tumor = tumors$samples, cell_line = lines$samples),
    libraries = normalized$libraries,
    clusters = list(tumor = target_clusters, cell_line = ref_clusters),
    log_cpm = list(tumor = target, cell_line = ref),
    aligned = list(tumor = aligned$corrected, cell_line = ref_residual),
    mnn_pairs = aligned$pairs,
    session = sessionInfo()
  )
  temporary <- tempfile(tmpdir = dirname(output_file), fileext = ".rds")
  on.exit(unlink(temporary), add = TRUE)
  saveRDS(result, temporary)
  if (!file.rename(temporary, output_file)) stop("Could not save the alignment output: ", output_file)
  message(sprintf("Saved %d MNN pairs to %s", nrow(result$mnn_pairs), output_file))
  invisible(result)
}

if (sys.nframe() == 0L) {
  arguments <- commandArgs(trailingOnly = TRUE)
  if (length(arguments) > 2L) stop("Usage: Rscript run_celligner_logcpm.R [INPUT_RDS [OUTPUT_RDS]]")
  run_celligner_logcpm(input_rds = if (length(arguments)) arguments[[1L]] else NULL,
                       output_file = if (length(arguments) == 2L) arguments[[2L]] else NULL)
}
