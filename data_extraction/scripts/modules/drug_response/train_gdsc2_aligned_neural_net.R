# Run with Rscript train_gdsc2_aligned_neural_net.R, or source this file
# in RStudio and call train_gdsc2_aligned_neural_net(). Uses R's nnet package.

aligned_training_dir <- local({
  files <- Filter(Negate(is.null), lapply(sys.frames(), function(frame) frame$ofile))
  arg <- grep("^--file=", commandArgs(FALSE), value = TRUE)
  path <- if (length(files)) tail(files, 1L)[[1L]] else sub("^--file=", "", arg[1L])
  if (is.na(path) || path == "-") getwd() else dirname(normalizePath(path, mustWork = TRUE))
})
aligned_models_dir <- file.path(dirname(dirname(dirname(aligned_training_dir))), "data_load_raw", "Models")

read_aligned_gdsc2_panel <- function(alignment_file, response_file, metadata_file) {
  aligned <- readRDS(alignment_file)$aligned$cell_line
  response <- read.csv(response_file, check.names = FALSE, fileEncoding = "UTF-8-BOM",
                       stringsAsFactors = FALSE, colClasses = c(drug_id = "character"))
  response <- response[which(response$response_source == "GDSC2" &
                               response$sanger_model_id %in% rownames(aligned) &
                               is.finite(response$gdsc2_ln_ic50)), , drop = FALSE]
  ids <- rownames(aligned)[rownames(aligned) %in% response$sanger_model_id]
  by_drug <- split(response$sanger_model_id, response$drug_id)
  complete_ids <- names(by_drug)[vapply(by_drug, setequal, logical(1L), ids)]
  response <- response[response$drug_id %in% complete_ids, , drop = FALSE]
  keep_fields <- c("sanger_model_id", "depmap_model_id", "drug_id", "drug_name", "response_source",
                   "gdsc2_ln_ic50", "gdsc2_min_conc", "gdsc2_max_conc")
  response <- response[, keep_fields, drop = FALSE]
  drugs <- unique(response[c("drug_id", "drug_name")])
  drugs <- drugs[order(as.integer(drugs$drug_id)), , drop = FALSE]
  stopifnot(length(ids) == 48L, !anyDuplicated(ids), ncol(aligned) == 2500L,
            !anyDuplicated(colnames(aligned)), all(is.finite(aligned[ids, , drop = FALSE])),
            nrow(drugs) == 69L, !anyDuplicated(drugs$drug_name), !anyDuplicated(drugs$drug_id),
            nrow(response) == length(ids) * nrow(drugs),
            !anyDuplicated(response[c("sanger_model_id", "drug_id")]),
            all(is.finite(response$gdsc2_min_conc) & response$gdsc2_min_conc > 0),
            all(is.finite(response$gdsc2_max_conc) & response$gdsc2_max_conc >= response$gdsc2_min_conc))
  response$ic50_outside_tested_range <- with(response,
    gdsc2_ln_ic50 < log(gdsc2_min_conc) | gdsc2_ln_ic50 > log(gdsc2_max_conc))

  metadata <- read.csv(metadata_file, check.names = FALSE, fileEncoding = "UTF-8-BOM",
                       colClasses = "character", stringsAsFactors = FALSE)
  stopifnot(!anyDuplicated(metadata$sanger_model_id))
  samples <- metadata[match(ids, metadata$sanger_model_id),
                      c("sanger_model_id", "depmap_model_id", "model_name", "broad_patient_id"),
                      drop = FALSE]
  row_ix <- match(response$sanger_model_id, ids)
  col_ix <- match(response$drug_id, drugs$drug_id)
  stopifnot(!anyNA(samples), all(nzchar(samples$broad_patient_id)),
            identical(samples$sanger_model_id, ids),
            identical(response$depmap_model_id, samples$depmap_model_id[row_ix]))
  y <- matrix(NA_real_, nrow = length(ids), ncol = nrow(drugs), dimnames = list(ids, drugs$drug_id))
  y[cbind(row_ix, col_ix)] <- response$gdsc2_ln_ic50
  stopifnot(all(is.finite(y)))
  list(expression = aligned[ids, , drop = FALSE], ln_ic50 = y, samples = samples,
       drugs = drugs, responses = response)
}

fit_network_preprocessing <- function(expression, y, ridge, n_components) {
  gene <- ridge$fit_expression_preprocessing(expression)
  scaled <- ridge$transform_expression(expression, gene)
  pca <- prcomp(scaled, center = FALSE, scale. = FALSE, rank. = n_components)
  pc_scale <- pca$sdev[seq_len(ncol(pca$rotation))]
  response_center <- colMeans(y)
  response_scale <- apply(y, 2L, sd)
  stopifnot(length(pc_scale) == n_components, all(is.finite(pc_scale) & pc_scale > 0),
            all(is.finite(response_scale) & response_scale > 0))
  # Combine training gene scaling and PC-score scaling into one projection.
  projection <- sweep(sweep(pca$rotation, 1L, gene$scale, "/"), 2L, pc_scale, "/")
  list(gene_mean = gene$center, projection = projection, response_center = response_center,
       response_scale = response_scale)
}

network_features <- function(expression, preprocessing) {
  genes <- rownames(preprocessing$projection)
  if (!is.matrix(expression) || !all(genes %in% colnames(expression)) ||
      anyDuplicated(colnames(expression))) stop("Provide a samples-by-genes matrix with the saved gene IDs.")
  x <- expression[, genes, drop = FALSE]
  if (any(!is.finite(x))) stop("Provide finite aligned expression values.")
  sweep(x, 2L, preprocessing$gene_mean, "-") %*% preprocessing$projection
}

scale_network_responses <- function(y, preprocessing) {
  sweep(sweep(y, 2L, preprocessing$response_center, "-"), 2L, preprocessing$response_scale, "/")
}

fit_gdsc2_network <- function(x, y, decay, hidden_units, seed) {
  set.seed(seed)
  nnet::nnet(x, y, size = hidden_units, linout = TRUE, decay = decay,
             maxit = 600L, reltol = 1e-7, trace = FALSE)
}

predict_gdsc2_aligned_neural_net <- function(model, aligned_expression) {
  if (!requireNamespace("nnet", quietly = TRUE)) stop("Install the R package nnet.")
  prep <- model$preprocessing
  x <- network_features(aligned_expression, prep)
  standardized <- predict(model$network, x, type = "raw")
  predicted <- sweep(sweep(standardized, 2L, prep$response_scale, "*"), 2L, prep$response_center, "+")
  dimnames(predicted) <- list(rownames(aligned_expression), names(prep$response_center))
  predicted
}

tune_network_decay <- function(expression, y, folds, candidates, ridge, n_components,
                               hidden_units, seed) {
  squared_error <- numeric(length(candidates))
  for (fold in sort(unique(folds))) {
    train <- folds != fold
    prep <- fit_network_preprocessing(expression[train, , drop = FALSE], y[train, , drop = FALSE],
                                      ridge, n_components)
    x <- network_features(expression, prep)
    z <- scale_network_responses(y, prep)
    for (i in seq_along(candidates)) {
      model <- fit_gdsc2_network(x[train, , drop = FALSE], z[train, , drop = FALSE],
                                 candidates[i], hidden_units, seed + fold)
      prediction <- predict(model, x[!train, , drop = FALSE], type = "raw")
      squared_error[i] <- squared_error[i] + sum((prediction - z[!train, , drop = FALSE])^2)
    }
  }
  stopifnot(all(is.finite(squared_error)))
  candidates[which.min(squared_error)]
}

train_gdsc2_aligned_neural_net <- function(
    output_dir = file.path(aligned_models_dir, "drug_response"), seed = 20261116L) {
  if (!requireNamespace("nnet", quietly = TRUE)) stop("Install the R package nnet.")
  ridge <- new.env()
  ridge$gdsc2_ridge_autorun <- FALSE
  sys.source(file.path(aligned_training_dir, "train_gdsc2_ridge.R"), envir = ridge)
  models <- aligned_models_dir
  cell_line_inputs <- file.path(dirname(models), "cell_line_inputs")
  inputs <- c(alignment = file.path(models, "celligner_crc_1000_logcpm.rds"),
              responses = file.path(cell_line_inputs, "crc_merged_drug_response_61_models_ic50_filtered.csv"),
              metadata = file.path(cell_line_inputs, "crc_61_model_metadata.csv"))
  data <- read_aligned_gdsc2_panel(inputs[["alignment"]], inputs[["responses"]], inputs[["metadata"]])
  x <- data$expression
  y <- data$ln_ic50
  groups <- data$samples$broad_patient_id
  n_components <- 8L
  hidden_units <- 4L
  decay_candidates <- c(100, 10, 1, 0.1)

  message("Evaluating ridge and the training-mean baseline on 48 lines and 69 drugs.")
  ridge_result <- ridge$evaluate_gdsc2_ridge(data, seed = seed)
  folds <- ridge_result$folds$fold
  nn_prediction <- matrix(NA_real_, nrow(y), ncol(y), dimnames = dimnames(y))
  network_folds <- vector("list", 5L)
  for (fold in seq_len(5L)) {
    train <- folds != fold
    inner <- ridge$make_grouped_folds(groups[train], k = 4L, seed = seed + fold)
    x_train <- x[train, , drop = FALSE]
    y_train <- y[train, , drop = FALSE]
    decay <- tune_network_decay(x_train, y_train, inner, decay_candidates, ridge,
                                n_components, hidden_units, seed + 50L * fold)
    prep <- fit_network_preprocessing(x_train, y_train, ridge, n_components)
    fit <- fit_gdsc2_network(network_features(x_train, prep), scale_network_responses(y_train, prep),
                            decay, hidden_units, seed + 50L * fold)
    nn_prediction[!train, ] <- predict_gdsc2_aligned_neural_net(
      list(network = fit, preprocessing = prep), x[!train, , drop = FALSE])
    network_folds[[fold]] <- data.frame(fold = fold, n_train = sum(train), n_test = sum(!train),
                                        network_decay = decay, convergence = fit$convergence)
    message(sprintf("Finished fold %d of 5 with neural-network decay %g.", fold, decay))
  }

  observed <- ridge_result$out_of_fold
  index <- cbind(match(observed$sanger_model_id, rownames(y)), match(observed$drug_id, colnames(y)))
  observed$neural_net_ln_ic50 <- nn_prediction[index]
  ridge_prediction <- baseline <- nn_prediction
  ridge_prediction[index] <- observed$ridge_ln_ic50
  baseline[index] <- observed$baseline_ln_ic50
  stopifnot(all(is.finite(nn_prediction)), all(is.finite(ridge_prediction)), all(is.finite(baseline)),
            identical(y[index], observed$gdsc2_ln_ic50))

  rmse <- function(errors) sqrt(mean(errors^2))
  metrics <- ridge_result$metrics
  errors <- nn_prediction - y
  metrics$neural_net_rmse <- sqrt(colMeans(errors^2))
  metrics$neural_net_mae <- colMeans(abs(errors))
  metrics$neural_net_pearson_r <- vapply(seq_len(ncol(y)), function(i) {
    if (sd(nn_prediction[, i]) == 0 || sd(y[, i]) == 0) return(NA_real_)
    cor(nn_prediction[, i], y[, i])
  }, numeric(1L))
  metrics$neural_net_rmse_in_range <- vapply(metrics$drug_id, function(drug_id) {
    z <- observed[observed$drug_id == drug_id & !observed$ic50_outside_tested_range, ]
    if (nrow(z)) rmse(z$neural_net_ln_ic50 - z$gdsc2_ln_ic50) else NA_real_
  }, numeric(1L))
  stopifnot(identical(metrics$drug_id, colnames(y)))
  ranks <- data.frame(sanger_model_id = rownames(y), fold = folds)
  benchmark <- list(neural_net = nn_prediction, ridge = ridge_prediction, mean_baseline = baseline)
  summaries <- list()
  for (method in names(benchmark)) {
    predicted <- benchmark[[method]]
    rank_cor <- vapply(seq_len(nrow(y)), function(i) {
      cor(predicted[i, ], y[i, ], method = "spearman")
    }, numeric(1L))
    top <- max.col(-predicted, ties.method = "first")
    hit <- y[cbind(seq_len(nrow(y)), top)] == apply(y, 1L, min)
    ranks[[paste0(method, "_spearman")]] <- rank_cor
    ranks[[paste0(method, "_top_drug_id")]] <- colnames(y)[top]
    ranks[[paste0(method, "_top_drug_correct")]] <- hit
    summaries[[method]] <- data.frame(
      model = method, mean_drug_rmse = mean(sqrt(colMeans((predicted - y)^2))),
      mean_drug_mae = mean(abs(predicted - y)), mean_within_line_spearman = mean(rank_cor),
      top_drug_correct = sum(hit), n_lines = nrow(y))
  }
  summary <- do.call(rbind, summaries)

  message("Tuning decay for the final model and refitting on all 48 lines.")
  final_decay <- tune_network_decay(x, y, folds, decay_candidates, ridge, n_components,
                                    hidden_units, seed + 500L)
  final_prep <- fit_network_preprocessing(x, y, ridge, n_components)
  final_fit <- fit_gdsc2_network(network_features(x, final_prep), scale_network_responses(y, final_prep),
                                 final_decay, hidden_units, seed + 500L)
  result <- list(
    settings = list(seed = seed, outer_folds = 5L, inner_folds = 4L, n_components = n_components,
                    hidden_units = hidden_units, decay_candidates = decay_candidates),
    input_files = inputs, drugs = data$drugs, summary = summary, metrics = metrics,
    folds = ridge_result$folds, neural_net_folds = do.call(rbind, network_folds),
    ridge_fold_details = ridge_result$fold_details, out_of_fold = observed, ranks = ranks,
    neural_net = list(network = final_fit, preprocessing = final_prep, decay = final_decay),
    ridge = ridge_result$final_model
  )
  dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
  rds <- file.path(output_dir, "gdsc2_aligned_69_models.rds")
  csv <- file.path(output_dir, "gdsc2_aligned_69_cv_metrics.csv")
  pending <- c(tempfile(tmpdir = output_dir, fileext = ".rds"), tempfile(tmpdir = output_dir, fileext = ".csv"))
  on.exit(unlink(pending), add = TRUE)
  saveRDS(result, pending[1L])
  write.csv(metrics, pending[2L], row.names = FALSE)
  if (!file.rename(pending[1L], rds) || !file.rename(pending[2L], csv)) {
    stop("Could not publish the model and metrics in ", output_dir)
  }
  print(summary, digits = 4L, row.names = FALSE)
  invisible(result)
}

if (sys.nframe() == 0L) train_gdsc2_aligned_neural_net()
