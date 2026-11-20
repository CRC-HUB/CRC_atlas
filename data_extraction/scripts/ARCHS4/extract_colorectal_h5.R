# Extract samples with colorectal terms or known colorectal cell-line names
# in their title, source, or characteristics. The subset can include non-tumor
# samples with matching annotations.
#
# Usage
#   Rscript extract_colorectal_h5.R [INPUT_H5 [OUTPUT_H5]]
#   Requires Bioconductor's rhdf5 package.
#
# Inputs and outputs
#   Reads input_data/ARCHS4/human_gene_v2.5.h5 by default.
#   Writes colorectal_by_sample_metadata.h5 alongside the input by default.
#   Keeps the original gene axis, selected sample metadata, and the corresponding
#   expression entries. Provide a distinct output path when rerunning.
#
# Functions
#   colorectal_sample_indices identifies rows by sample annotations.
#   copy_colorectal_h5 copies metadata and expression in batches and checks
#   the data against the source.
#   extract_colorectal_h5 validates the paths and publishes the verified subset.

colorectal_sample_indices <- function(input, sample_count) {
  fields <- c("title", "source_name_ch1", "characteristics_ch1")
  annotations <- lapply(fields, function(field) {
    values <- as.character(rhdf5::h5read(input, paste0("/meta/samples/", field)))
    if (length(values) != sample_count) stop("Unexpected sample metadata length: ", field)
    values[is.na(values)] <- ""
    values
  })
  text <- do.call(paste, annotations)
  tissue <- "\\b(?:CRC|colorectal|colorectum|colon|colonic|rectal|rectum|rectosigmoid|cecum|caecum|cecal|caecal|large bowel|large intestine)\\b"
  cell_line <- "(?<![[:alnum:]])(?:HCT[ -]?(?:116|15|8)|HT[ -]?29|SW[ -]?(?:480|620|48)|DLD[ -]?1|Caco[ -]?2|RKO|LS[ -]?174T|H[ -]?508)(?![[:alnum:]])"
  which(grepl(tissue, text, ignore.case = TRUE, perl = TRUE) |
        grepl(cell_line, text, ignore.case = TRUE, perl = TRUE))
}

copy_colorectal_h5 <- function(input, partial, indices, sample_count, gene_count) {
  if (!rhdf5::h5createFile(partial)) stop("Could not create ", partial)
  output <- rhdf5::H5Fopen(partial, flags = "H5F_ACC_RDWR")
  on.exit(rhdf5::H5Fclose(output), add = TRUE)

  rhdf5::H5Ocopy(input, "/meta", output, "/meta")
  rhdf5::h5createGroup(output, "/data")
  source_samples <- rhdf5::H5Gopen(input, "/meta/samples")
  entries <- tryCatch(rhdf5::h5ls(source_samples, recursive = FALSE),
                      finally = rhdf5::H5Gclose(source_samples))
  if (any(entries$otype != "H5I_DATASET") || any(entries$dim != as.character(sample_count))) {
    stop("Unexpected sample metadata structure.")
  }
  for (name in entries$name) {
    path <- paste0("/meta/samples/", name)
    values <- rhdf5::h5read(input, path)[indices]
    dataset <- rhdf5::H5Dopen(output, path)
    resized <- tryCatch(rhdf5::H5Dset_extent(dataset, length(indices)),
                        finally = rhdf5::H5Dclose(dataset))
    if (!resized) stop("Could not resize ", path)
    rhdf5::h5write(values, output, path)
    if (!identical(unname(values), unname(rhdf5::h5read(output, path)))) {
      stop("Metadata verification failed: ", path)
    }
  }

  expression <- "/data/expression"
  local({
    original <- rhdf5::H5Dopen(input, expression)
    on.exit(rhdf5::H5Dclose(original), add = TRUE, after = FALSE)
    original_space <- rhdf5::H5Dget_space(original)
    on.exit(rhdf5::H5Sclose(original_space), add = TRUE, after = FALSE)
    dimensions <- rhdf5::H5Sget_simple_extent_dims(original_space)$size
    if (!identical(as.integer(dimensions), c(sample_count, gene_count))) {
      stop("Expression dimensions do not match sample and gene metadata.")
    }
    properties <- rhdf5::H5Dget_create_plist(original)
    on.exit(rhdf5::H5Pclose(properties), add = TRUE, after = FALSE)
    space <- rhdf5::H5Screate_simple(c(length(indices), gene_count), maxdims = c(-1, gene_count))
    on.exit(rhdf5::H5Sclose(space), add = TRUE, after = FALSE)
    created <- rhdf5::H5Dcreate(output, expression, rhdf5::H5Dget_type(original), space, dcpl = properties)
    if (identical(created, FALSE)) stop("Could not create the expression dataset.")
    rhdf5::H5Dclose(created)
  })

  # Copy all genes in blocks to keep only a slice of the matrix in memory.
  batch_size <- 250L
  output_rows <- seq_along(indices)
  for (start in seq.int(1L, gene_count, by = batch_size)) {
    genes <- seq.int(start, min(start + batch_size - 1L, gene_count))
    values <- rhdf5::h5read(input, expression, index = list(indices, genes))
    if (anyNA(values) || any(values < 0L)) stop("Invalid count values at gene index ", start)
    rhdf5::h5write(values, output, expression, index = list(output_rows, genes))
    check <- rhdf5::h5read(output, expression, index = list(output_rows, genes))
    if (!identical(unname(values), unname(check))) {
      stop("Expression verification failed at gene index ", start)
    }
    message("Copied and verified ", max(genes), " of ", gene_count, " genes.")
  }
}

extract_colorectal_h5 <- function(input_h5, output_h5) {
  if (!requireNamespace("rhdf5", quietly = TRUE)) {
    stop('Install rhdf5 with BiocManager::install("rhdf5").')
  }
  input_h5 <- normalizePath(input_h5, mustWork = TRUE)
  output_h5 <- file.path(normalizePath(dirname(output_h5), mustWork = TRUE), basename(output_h5))
  if (file.exists(output_h5)) stop("Output already exists: ", output_h5)
  input <- rhdf5::H5Fopen(input_h5, flags = "H5F_ACC_RDONLY")
  on.exit(rhdf5::H5Fclose(input), add = TRUE)

  sample_count <- length(rhdf5::h5read(input, "/meta/samples/geo_accession"))
  gene_count <- length(rhdf5::h5read(input, "/meta/genes/symbol"))
  if (!sample_count || !gene_count) stop("The input has no sample or gene metadata.")
  indices <- colorectal_sample_indices(input, sample_count)
  if (!length(indices)) stop("No samples matched the colorectal terms.")
  message("Selected ", length(indices), " of ", sample_count, " samples.")

  partial <- tempfile(pattern = paste0(basename(output_h5), ".partial-"), tmpdir = dirname(output_h5))
  on.exit(unlink(partial), add = TRUE)
  copy_colorectal_h5(input, partial, indices, sample_count, gene_count)
  if (file.exists(output_h5) || !file.rename(partial, output_h5)) {
    stop("Could not save the verified output: ", output_h5)
  }
  message("Saved ", output_h5)
  invisible(length(indices))
}

if (sys.nframe() == 0L) {
  args <- commandArgs(trailingOnly = TRUE)
  usage <- "Usage: Rscript extract_colorectal_h5.R [INPUT_H5 [OUTPUT_H5]]"
  if (identical(args, "--help")) {
    cat(usage, "\n")
    quit(save = "no", status = 0L)
  }
  if (length(args) > 2L || any(startsWith(args, "--"))) stop(usage)
  file_arg <- grep("^--file=", commandArgs(FALSE), value = TRUE)[[1L]]
  script_dir <- dirname(normalizePath(sub("^--file=", "", file_arg), mustWork = TRUE))
  archs4_dir <- file.path(dirname(dirname(script_dir)), "input_data", "ARCHS4")
  input_h5 <- if (length(args)) args[[1L]] else file.path(archs4_dir, "human_gene_v2.5.h5")
  output_h5 <- if (length(args) == 2L) args[[2L]] else file.path(dirname(input_h5), "colorectal_by_sample_metadata.h5")
  extract_colorectal_h5(input_h5, output_h5)
}
