# Prepare the matched expression and response data for the three GDSC2 drugs.
# Run with Rscript or source this file from RStudio. Uses base R.

prepare_drug_response_data <- function(input_dir, output_file) {
  drugs <- data.frame(
    drug_id = c("1073", "1089", "1088"),
    drug_name = c("5-Fluorouracil", "Oxaliplatin", "Irinotecan")
  )

  read_table <- function(filename, ...) {
    read.csv(
      file.path(input_dir, filename),
      fileEncoding = "UTF-8-BOM",
      check.names = FALSE,
      na.strings = c("", "NA"),
      ...
    )
  }

  responses <- read_table("crc_merged_drug_response_61_models_ic50_filtered.csv")
  response_fields <- c(
    "sanger_model_id", "depmap_model_id", "response_source", "drug_id",
    "drug_name", "gdsc2_ln_ic50", "gdsc2_min_conc", "gdsc2_max_conc"
  )
  responses <- responses[
    which(responses$response_source == "GDSC2" & responses$drug_id %in% drugs$drug_id),
    response_fields
  ]
  if (anyNA(responses) ||
      any(!is.finite(responses$gdsc2_ln_ic50)) ||
      anyDuplicated(responses[c("sanger_model_id", "drug_id")])) {
    stop("Expected one finite GDSC2 LN_IC50 per cell line and drug ID.")
  }
  drug_index <- match(responses$drug_id, drugs$drug_id)
  if (!identical(responses$drug_name, drugs$drug_name[drug_index])) {
    stop("A GDSC2 drug ID has an unexpected drug name.")
  }
  if (any(!is.finite(responses$gdsc2_min_conc)) ||
      any(!is.finite(responses$gdsc2_max_conc)) ||
      any(responses$gdsc2_min_conc <= 0 |
          responses$gdsc2_max_conc < responses$gdsc2_min_conc)) {
    stop("Invalid tested concentration range in the GDSC2 rows.")
  }
  responses$ic50_outside_tested_range <- with(
    responses,
    gdsc2_ln_ic50 < log(gdsc2_min_conc) | gdsc2_ln_ic50 > log(gdsc2_max_conc)
  )

  expression_file <- "crc_log2tpm_61_drug_screen_models.csv"
  profile_info <- read_table(
    expression_file, header = FALSE, nrows = 4L, colClasses = "character"
  )
  if (!identical(profile_info[1:3, 1], c("model_id", "model_name", "data_source")) ||
      !identical(
        unname(unlist(profile_info[4, 1:3])),
        c("gene_symbol", "ensembl_gene_id", "gene_id")
      )) {
    stop("Unexpected expression table headers.")
  }
  expression_ids <- unname(unlist(profile_info[1, -(1:3)]))
  if (anyNA(expression_ids) || anyDuplicated(expression_ids)) {
    stop("RNA expression columns must have unique Sanger model IDs.")
  }
  model_ids <- expression_ids[expression_ids %in% responses$sanger_model_id]
  if (!length(model_ids) || !setequal(model_ids, responses$sanger_model_id)) {
    stop("One or more GDSC2 model IDs have no matching RNA expression column.")
  }

  response_sets <- lapply(drugs$drug_id, function(id) {
    rows <- responses[responses$drug_id == id, ]
    if (!setequal(rows$sanger_model_id, model_ids)) {
      stop("The pilot drugs must cover the same expression models. Check drug ID ", id, ".")
    }
    rows[match(model_ids, rows$sanger_model_id), ]
  })
  ln_ic50 <- do.call(cbind, lapply(response_sets, function(rows) rows$gdsc2_ln_ic50))
  dimnames(ln_ic50) <- list(model_ids, drugs$drug_id)
  responses <- do.call(rbind, response_sets)
  rownames(responses) <- NULL

  metadata <- read_table("crc_61_model_metadata.csv")
  if (anyDuplicated(metadata$sanger_model_id)) {
    stop("Expected one metadata row per Sanger model ID.")
  }
  samples <- metadata[
    match(model_ids, metadata$sanger_model_id),
    c("sanger_model_id", "depmap_model_id", "model_name", "broad_patient_id")
  ]
  response_sample_index <- match(responses$sanger_model_id, samples$sanger_model_id)
  if (anyNA(samples) || !identical(samples$depmap_model_id[response_sample_index],
                                  responses$depmap_model_id)) {
    stop("Missing sample metadata or an inconsistent Sanger-to-DepMap ID mapping.")
  }
  expression_columns <- match(model_ids, expression_ids) + 3L
  samples$rna_source <- unname(unlist(profile_info[3, expression_columns]))
  rownames(samples) <- NULL

  columns <- rep("NULL", ncol(profile_info))
  columns[1:3] <- "character"
  columns[expression_columns] <- "numeric"
  expression <- read_table(
    expression_file, header = FALSE, skip = 4L, colClasses = columns, fill = FALSE
  )
  genes <- expression[1:3]
  names(genes) <- c("gene_symbol", "ensembl_gene_id", "gene_id")
  if (!nrow(genes) || anyNA(genes$gene_id) || anyDuplicated(genes$gene_id)) {
    stop("Expression rows must have unique source gene IDs.")
  }
  # Keep source gene IDs as unique keys, including when Ensembl IDs repeat.
  X <- t(as.matrix(expression[-(1:3)]))
  dimnames(X) <- list(model_ids, genes$gene_id)
  if (any(is.infinite(X))) {
    stop("Infinite expression values found.")
  }
  # Keep missing values and constant genes for preprocessing inside training folds.
  prepared <- list(
    expression = X,
    ln_ic50 = ln_ic50,
    drugs = drugs,
    samples = samples,
    genes = genes,
    responses = responses
  )
  saveRDS(prepared, output_file)

  message("Saved ", nrow(X), " cell lines, ", ncol(X), " genes, and ",
          nrow(responses), " GDSC2 response rows to ", output_file)
  message(sum(colSums(is.na(X)) > 0L), " genes have at least one missing expression value.")
  invisible(prepared)
}

script_file <- if (sys.nframe() > 0L) {
  sys.frame(1L)$ofile
} else {
  sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE))
}
if (length(script_file) == 1L) {
  script_dir <- dirname(normalizePath(script_file, mustWork = TRUE))
  raw_dir <- file.path(dirname(dirname(dirname(script_dir))), "data_load_raw")
  prepare_drug_response_data(
    input_dir = file.path(raw_dir, "cell_line_inputs"),
    output_file = file.path(raw_dir, "Models", "drug_response", "gdsc2_drug_response_training_data.rds")
  )
}
