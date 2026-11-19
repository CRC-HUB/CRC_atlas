# Run with Rscript prepare_celligner_crc_1000.R, or source it in RStudio and
# call prepare_celligner_crc_1000(). Requires Bioconductor's rhdf5.

crc_input_script_dir <- local({
  files <- Filter(Negate(is.null), lapply(sys.frames(), function(frame) frame$ofile))
  arg <- grep("^--file=", commandArgs(FALSE), value = TRUE)
  path <- if (length(files)) tail(files, 1L)[[1L]] else sub("^--file=", "", arg[1L])
  if (is.na(path) || path == "-") getwd() else dirname(normalizePath(path, mustWork = TRUE))
})
crc_input_models_dir <- file.path(dirname(dirname(crc_input_script_dir)), "data_load_raw", "Models")

# The GEO series descriptions establish that these are human bulk tumor
# datasets. Each rule then requires the primary tumor or pretreatment biopsy
# label used by that study's sample records.
crc_tumor_rules <- function() {
  source_is <- function(s, text) tolower(trimws(s$source)) %in% tolower(text)
  field_is <- function(s, key, value) {
    pattern <- paste0("(?:^|[,;])\\s*", key, ":\\s*(?:", value, ")\\s*(?:[,;]|$)")
    grepl(pattern, s$characteristics, ignore.case = TRUE, perl = TRUE)
  }
  title_is <- function(s, pattern) grepl(pattern, s$title, ignore.case = TRUE, perl = TRUE)

  list(
    GSE196576 = function(s) source_is(s, "primary tumor") &
      field_is(s, "tumor type", "metastatic colorectal cancer"),
    GSE180440 = function(s) source_is(s, "colon cancer") &
      field_is(s, "tissue", "colon cancer") & title_is(s, ": *[0-9]+ +tumou?r$"),
    GSE241699 = function(s) source_is(s, "colorectal cancer") &
      field_is(s, "diagnosis", "colon cancer|rectal cancer") & title_is(s, "^CRC_[0-9]+T$"),
    GSE156451 = function(s) source_is(s, "tumor from colorectal cancer patient") &
      field_is(s, "diagnosis", "colorectal cancer") & field_is(s, "tissue", "tumor") &
      title_is(s, "^T[0-9]+-RNA$"),
    GSE156281 = function(s) source_is(s, "biopsy") &
      field_is(s, "disease state", "rectal cancer") & field_is(s, "tissue", "tumor") &
      title_is(s, "tumor biopsy$"),
    GSE183984 = function(s) source_is(s, "colorectal cancer") &
      field_is(s, "tissue", "primary tumor \\(colorectum\\)") &
      field_is(s, "time point", "pre-treatment"),
    GSE213092 = function(s) source_is(s, c("colon", "rectum")) &
      field_is(s, "disease state", "(?:early|late)-onset colorectal cancer") &
      title_is(s, "^HRCRC[0-9]+$"),
    GSE132024 = function(s) source_is(s, "colorectal tumor tissue") &
      field_is(s, "tissue", "colorectal tumor") & field_is(s, "patient number", "patient [0-9]+"),
    GSE107422 = function(s) source_is(s, "primary colorectal cancer") &
      title_is(s, "^primary colorectal cancer AMC-R[0-9]+$"),
    GSE152395 = function(s) source_is(s, c("intestine large colon", "intestine large rectum")) &
      field_is(s, "tumor type", "primary tumor"),
    GSE146009 = function(s) source_is(s, "tumor tissue (colon)") &
      field_is(s, "tissue", "tumor tissue \\(colon\\)"),
    GSE50760 = function(s) source_is(s, "primary colorectal cancer") &
      field_is(s, "tissue", "primary colorectal cancer"),
    GSE104836 = function(s) source_is(s, "colon") &
      field_is(s, "tissue", "colon cancer tissue") & title_is(s, "^[0-9]+C$")
  )
}

crc_tumor_candidates <- function(h5) {
  fields <- c(gsm = "geo_accession", series = "series_id", title = "title",
              source = "source_name_ch1", characteristics = "characteristics_ch1",
              species = "organism_ch1", assay = "library_strategy", relation = "relation")
  meta <- as.data.frame(lapply(fields, function(field) {
    as.character(rhdf5::h5read(h5, paste0("/meta/samples/", field)))
  }))
  stopifnot(!anyNA(meta$gsm), !anyDuplicated(meta$gsm),
            all(grepl("^GSM[0-9]+$", meta$gsm)))
  meta$h5_row <- seq_len(nrow(meta))
  series <- regmatches(meta$series, gregexpr("GSE[0-9]+", meta$series))
  human_rna <- which(meta$species == "Homo sapiens" & meta$assay == "RNA-Seq")
  meta <- meta[human_rna, , drop = FALSE]
  series <- series[human_rna]

  rules <- crc_tumor_rules()
  candidates <- lapply(names(rules), function(gse) {
    belongs <- vapply(series, function(ids) gse %in% ids, logical(1L))
    s <- meta[which(belongs), , drop = FALSE]
    s <- s[which(rules[[gse]](s)), , drop = FALSE]
    s$gse <- rep(gse, nrow(s))
    s
  })
  candidates <- do.call(rbind, candidates)

  capture <- function(text, pattern) {
    pieces <- regmatches(text, regexec(pattern, text, ignore.case = TRUE, perl = TRUE))
    vapply(pieces, function(x) if (length(x) >= 2L) trimws(x[2L]) else "", "")
  }
  candidates$biosample <- capture(candidates$relation, "\\b(SAMN[0-9]+)\\b")
  subject <- capture(candidates$characteristics,
                     "(?:^|[,;])\\s*(?:patient number|individual|pair id):\\s*([^,;]+)")
  title_ids <- c(GSE180440 = ": *([0-9]+) +tumou?r$", GSE183984 = "^((?:PRE|PAIR)-R-[0-9]+)",
                 GSE50760 = "\\b(AMC_[0-9]+)-1\\b")
  for (gse in names(title_ids)) {
    i <- which(candidates$gse == gse & !nzchar(subject))
    subject[i] <- capture(candidates$title[i], title_ids[[gse]])
  }
  candidates$subject_id <- subject
  # Some studies expose a unique specimen title but no separate patient ID.
  specimen <- ifelse(nzchar(subject), subject, candidates$title)
  key <- paste(candidates$gse, toupper(trimws(specimen)))
  repeated_biosample <- nzchar(candidates$biosample) & duplicated(candidates$biosample)
  keep <- !duplicated(candidates$gsm) & !duplicated(key) & !repeated_biosample
  candidates[keep, , drop = FALSE]
}

read_crc_tumor_counts <- function(h5, sample_rows, gene_positions) {
  counts <- matrix(NA_real_, nrow = length(sample_rows), ncol = length(gene_positions))
  physical_order <- order(sample_rows)
  blocks <- split(physical_order, (seq_along(physical_order) - 1L) %/% 64L)
  for (block in blocks) {
    # Read contiguous gene columns within a bounded sample block, then subset
    # by position. This avoids thousands of tiny HDF5 gene selections.
    values <- rhdf5::h5read(h5, "/data/expression",
                            index = list(sample_rows[block], NULL), bit64conversion = "double")
    stopifnot(nrow(values) == length(block), ncol(values) >= max(gene_positions))
    counts[block, ] <- values[, gene_positions, drop = FALSE]
  }
  counts
}

prepare_celligner_crc_1000 <- function(
    output_file = file.path(crc_input_models_dir, "celligner_crc_1000_input.rds"),
    seed = 41L) {
  if (!requireNamespace("rhdf5", quietly = TRUE)) stop("Install the Bioconductor package rhdf5.")
  if (file.exists(output_file)) stop("Output already exists. Choose a new output_file: ", output_file)
  raw <- dirname(crc_input_models_dir)
  h5 <- file.path(raw, "ARCHS4", "colorectal_selected_with_verified_studies.h5")
  inputs <- file.path(raw, "cell_line_inputs")
  rsem <- file.path(inputs, "crc_rsem_expected_counts_61_drug_screen_models.csv")
  metadata <- file.path(inputs, "crc_61_model_metadata.csv")
  pilot <- new.env()
  source(file.path(crc_input_script_dir, "run_celligner_logcpm.R"), local = pilot)
  lines <- pilot$read_rsem_pilot(rsem, metadata)

  h5_id <- as.character(rhdf5::h5read(h5, "/meta/genes/ensembl_gene"))
  biotype <- as.character(rhdf5::h5read(h5, "/meta/genes/biotype"))
  stopifnot(length(h5_id) == length(biotype))
  unversion <- function(ids) sub("\\.[0-9]+$", "", ids)
  unique_ensg <- function(ids) {
    !is.na(ids) & grepl("^ENSG[0-9]+$", ids) & !duplicated(ids) & !duplicated(ids, fromLast = TRUE)
  }
  h5_id <- unversion(h5_id)
  line_id <- unversion(lines$ensembl)
  coding <- which(unique_ensg(h5_id) & !is.na(biotype) & biotype == "protein_coding")
  shared <- intersect(h5_id[coding], line_id[unique_ensg(line_id)])
  line_rows <- match(shared, line_id)
  complete <- rowSums(is.finite(lines$counts[line_rows, , drop = FALSE])) == ncol(lines$counts)
  genes <- shared[complete]
  message(sprintf("%s shared protein-coding IDs; %s complete across all 60 cell lines.",
                  length(shared), length(genes)))
  if (length(genes) != 19363L) {
    stop("The current inputs do not reproduce the requested 19,363-gene set. Check the input versions.")
  }
  gene_positions <- match(genes, h5_id)
  cell_line_counts <- t(lines$counts[line_rows[complete], , drop = FALSE])
  colnames(cell_line_counts) <- genes
  stopifnot(nrow(cell_line_counts) == 60L, all(is.finite(cell_line_counts)),
            all(cell_line_counts >= 0), all(rowSums(cell_line_counts) > 0))

  candidates <- crc_tumor_candidates(h5)
  if (nrow(candidates) < 1000L || length(unique(candidates$gse)) < 2L) {
    stop("The reviewed study labels did not provide 1,000 qualifying tumors across multiple studies.")
  }
  message(sprintf("%d candidate tumors from %d reviewed GEO series.",
                  nrow(candidates), length(unique(candidates$gse))))
  set.seed(seed)
  shuffled <- candidates[sample.int(nrow(candidates)), , drop = FALSE]
  # Choose one candidate per study per round until reaching the requested total.
  round <- ave(seq_len(nrow(shuffled)), shuffled$gse, FUN = seq_along)
  queue <- shuffled[order(round, shuffled$gse), , drop = FALSE]
  checked <- 0L
  tumor_counts <- matrix(numeric(), nrow = 0L, ncol = length(genes))
  samples <- queue[integer(), , drop = FALSE]
  rejected <- samples
  while (nrow(samples) < 1000L && checked < nrow(queue)) {
    take <- seq.int(checked + 1L, min(nrow(queue), checked + 1000L - nrow(samples)))
    batch <- queue[take, , drop = FALSE]
    x <- read_crc_tumor_counts(h5, batch$h5_row, gene_positions)
    valid <- rowSums(!is.finite(x) | x < 0) == 0L & rowSums(x) > 0
    valid[is.na(valid)] <- FALSE
    tumor_counts <- rbind(tumor_counts, x[valid, , drop = FALSE])
    samples <- rbind(samples, batch[valid, , drop = FALSE])
    rejected <- rbind(rejected, batch[!valid, , drop = FALSE])
    checked <- max(take)
  }
  if (nrow(samples) != 1000L) stop("Fewer than 1,000 eligible tumors had usable counts for every required gene.")
  dimnames(tumor_counts) <- list(samples$gsm, genes)
  stopifnot(!anyDuplicated(samples$gsm), all(is.finite(tumor_counts)),
            identical(colnames(cell_line_counts), colnames(tumor_counts)))

  samples$geo_study_url <- paste0("https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=", samples$gse)
  studies <- as.data.frame(table(samples$gse), responseName = "selected_samples")
  names(studies)[1L] <- "gse"
  result <- list(tumor_counts = tumor_counts, cell_line_counts = cell_line_counts,
                 genes = genes, samples = samples, cell_lines = lines$samples, studies = studies,
                 rejected_expression_qc = rejected, seed = seed, shared_before_na_filter = length(shared),
                 input_files = c(h5 = h5, rsem = rsem, cell_line_metadata = metadata))
  dir.create(dirname(output_file), recursive = TRUE, showWarnings = FALSE)
  temporary <- tempfile(tmpdir = dirname(output_file), fileext = ".rds")
  on.exit(unlink(temporary), add = TRUE)
  saveRDS(result, temporary)
  if (file.exists(output_file) || !file.rename(temporary, output_file)) {
    stop("Could not publish the completed RDS: ", output_file)
  }
  message(sprintf("Saved %d tumors from %d studies and %d cell lines across %d genes to %s",
                  nrow(samples), nrow(studies), nrow(cell_line_counts), length(genes), output_file))
  invisible(result)
}

if (sys.nframe() == 0L) prepare_celligner_crc_1000()
