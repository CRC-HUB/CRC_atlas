# Train drug-response models on Celligner-aligned cell lines, predict tumor
# responses, test Hallmark associations, and export the data used by the app.
#
# Usage
#   Rscript run_gdsc2_drug_response.R [train | hallmark | export | all | --ridge-only]
#   Running with no arguments selects train. In RStudio, source this file
#   and call run_gdsc2_drug_response() with the command you want.
#   Neural network training and prediction require nnet. Exports use jsonlite.
#
# Inputs and outputs by command
#   train reads the Celligner alignment and curated cell-line response and
#   metadata CSVs. It fits 69 ridge models and one 69-output neural network
#   on 48 cell lines. It writes the aligned models RDS and CV metrics CSV
#   under input_data/Models/drug_response.
#   hallmark reads the saved neural network, aligned tumor profiles, and
#   ssGSEA scores. It writes predicted ln(IC50) values for 1,000 tumors and
#   tests their associations with Hallmark scores across GEO studies.
#   export packages saved models, alignment, tumor predictions, associations,
#   and scores into the app's TypeScript and JSON assets under app/src.
#   all runs train, hallmark, and export in that order.
#   --ridge-only uses the saved three-drug training RDS and writes the
#   standalone ridge results and metrics.
#
# Functions
#   Ridge models and validation
#     make_grouped_folds assigns cell lines by patient to validation folds.
#     fit_expression_preprocessing and transform_expression estimate and apply
#     training-derived gene selection, centering, and scaling.
#     ridge_system and ridge_weights set up and solve the ridge system.
#     tune_lambda selects ridge regularization by grouped cross-validation.
#     evaluate_gdsc2_ridge evaluates held-out predictions and refits the models.
#     train_gdsc2_ridge runs the separate three-drug benchmark.
#   Aligned panel and neural network
#     read_aligned_gdsc2_panel matches the cell lines and complete GDSC2 panel.
#     fit_network_preprocessing estimates the expression PCA and response scaling.
#     network_features and scale_network_responses apply those transformations.
#     fit_gdsc2_network fits the multi-output network with nnet.
#     predict_gdsc2_aligned_neural_net predicts responses on the original ln(IC50) scale.
#     tune_network_decay chooses network regularization within the training folds.
#     train_gdsc2_aligned_neural_net evaluates both model types and saves the fit.
#   Tumor analysis and app exports
#     study_sign_flip_p calculates p-values from within-study correlations.
#     run_tumor_hallmark_associations predicts tumor responses and tests associations.
#     export_prediction_benchmark writes the app's benchmark and alignment PCA.
#     export_tumor_results packages tumor predictions, scores, and associations.
#     export_gdsc2_app_data stages and publishes all three app assets.
#     run_gdsc2_drug_response dispatches the selected command.

drug_response_script_dir <- local({
  files <- Filter(Negate(is.null), lapply(sys.frames(), function(frame) frame$ofile))
  arg <- grep("^--file=", commandArgs(FALSE), value = TRUE)
  path <- if (length(files)) tail(files, 1L)[[1L]] else sub("^--file=", "", arg[1L])
  if (is.na(path) || path == "-") getwd() else dirname(normalizePath(path, mustWork = TRUE))
})
gdsc2_project_dir <- dirname(dirname(drug_response_script_dir))
gdsc2_models_dir <- file.path(gdsc2_project_dir, "input_data", "Models")

# Ridge regression and shared expression preprocessing

make_grouped_folds <- function(groups, k, seed) {
  patient_ids <- unique(groups)
  if (anyNA(groups) || any(!nzchar(groups)) || length(patient_ids) < k) {
    stop("Each line needs a patient ID, with at least one patient group per fold.")
  }
  set.seed(seed)
  assignment <- sample(rep(seq_len(k), length.out = length(patient_ids)))
  assignment[match(groups, patient_ids)]
}

fit_expression_preprocessing <- function(expression) {
  keep <- apply(expression, 2L, function(values) {
    observed <- values[!is.na(values)]
    length(observed) > 1L && any(observed != observed[1L])
  })
  if (!any(keep)) {
    stop("No genes vary among observed values in this training split.")
  }
  train <- expression[, keep, drop = FALSE]
  center <- colMeans(train, na.rm = TRUE)
  centered <- sweep(train, 2L, center, "-")
  # Zero on the centered scale is the training mean on the original scale.
  centered[is.na(centered)] <- 0
  scale <- sqrt(colSums(centered^2) / (nrow(train) - 1L))
  list(gene_ids = colnames(train), center = center, scale = scale)
}

transform_expression <- function(expression, preprocessing) {
  x <- expression[, preprocessing$gene_ids, drop = FALSE]
  x <- sweep(x, 2L, preprocessing$center, "-")
  x[is.na(x)] <- 0
  sweep(x, 2L, preprocessing$scale, "/")
}

ridge_system <- function(x, y) {
  # Solve ridge in sample space because there are many more genes than lines.
  gram <- tcrossprod(x) / ncol(x)
  decomposition <- eigen(gram, symmetric = TRUE)
  response_mean <- colMeans(y)
  list(
    vectors = decomposition$vectors,
    values = pmax(decomposition$values, 0),
    scores = crossprod(decomposition$vectors, sweep(y, 2L, response_mean, "-")),
    response_mean = response_mean
  )
}

ridge_weights <- function(system, lambda) {
  penalties <- rep_len(lambda, ncol(system$scores))
  system$vectors %*% (system$scores / outer(system$values, penalties, "+"))
}

tune_lambda <- function(expression, y, folds, candidates) {
  squared_errors <- matrix(0, nrow = length(candidates), ncol = ncol(y))
  for (fold in sort(unique(folds))) {
    train <- folds != fold
    valid <- !train
    preprocessing <- fit_expression_preprocessing(expression[train, , drop = FALSE])
    x_train <- transform_expression(expression[train, , drop = FALSE], preprocessing)
    x_valid <- transform_expression(expression[valid, , drop = FALSE], preprocessing)
    system <- ridge_system(x_train, y[train, , drop = FALSE])
    similarity <- tcrossprod(x_valid, x_train) / ncol(x_train)
    for (i in seq_along(candidates)) {
      prediction <- sweep(similarity %*% ridge_weights(system, candidates[i]),
                          2L, system$response_mean, "+")
      squared_errors[i, ] <- squared_errors[i, ] +
        colSums((prediction - y[valid, , drop = FALSE])^2)
    }
  }
  # Candidates are in decreasing order, so an exact tie favors more shrinkage.
  setNames(candidates[apply(squared_errors, 2L, which.min)], colnames(y))
}

evaluate_gdsc2_ridge <- function(data, seed = 20261116L) {
  expression <- data$expression
  y <- data$ln_ic50
  samples <- data$samples
  drugs <- data$drugs
  stopifnot(
    identical(rownames(expression), rownames(y)),
    identical(rownames(expression), samples$sanger_model_id),
    identical(colnames(y), drugs$drug_id),
    !any(is.infinite(expression)),
    all(is.finite(y))
  )
  groups <- samples$broad_patient_id
  folds <- make_grouped_folds(groups, k = 5L, seed = seed)
  candidates <- 10^seq(4, -4, by = -0.25)
  prediction <- baseline <- matrix(NA_real_, nrow(y), ncol(y), dimnames = dimnames(y))
  fold_details <- vector("list", 5L)

  for (fold in seq_len(5L)) {
    train <- folds != fold
    test <- !train
    inner <- make_grouped_folds(groups[train], k = 4L, seed = seed + fold)
    lambda <- tune_lambda(expression[train, , drop = FALSE], y[train, , drop = FALSE],
                          inner, candidates)
    preprocessing <- fit_expression_preprocessing(expression[train, , drop = FALSE])
    x_train <- transform_expression(expression[train, , drop = FALSE], preprocessing)
    x_test <- transform_expression(expression[test, , drop = FALSE], preprocessing)
    system <- ridge_system(x_train, y[train, , drop = FALSE])
    similarity <- tcrossprod(x_test, x_train) / ncol(x_train)
    prediction[test, ] <- sweep(similarity %*% ridge_weights(system, lambda),
                                2L, system$response_mean, "+")
    baseline[test, ] <- rep(system$response_mean, each = sum(test))
    fold_details[[fold]] <- data.frame(
      fold = fold, drug_id = drugs$drug_id, n_train = sum(train), n_test = sum(test),
      genes_retained = ncol(x_train), lambda = unname(lambda)
    )
  }
  stopifnot(all(is.finite(prediction)), all(is.finite(baseline)))

  out_of_fold <- data$responses
  index <- cbind(match(out_of_fold$sanger_model_id, rownames(y)),
                 match(out_of_fold$drug_id, colnames(y)))
  stopifnot(!anyNA(index), identical(y[index], out_of_fold$gdsc2_ln_ic50))
  out_of_fold$fold <- folds[index[, 1L]]
  out_of_fold$ridge_ln_ic50 <- prediction[index]
  out_of_fold$baseline_ln_ic50 <- baseline[index]
  rmse <- function(error) sqrt(mean(error^2))

  metrics <- do.call(rbind, lapply(drugs$drug_id, function(id) {
    rows <- out_of_fold[out_of_fold$drug_id == id, ]
    in_range <- !rows$ic50_outside_tested_range
    ridge_error <- rows$ridge_ln_ic50 - rows$gdsc2_ln_ic50
    baseline_error <- rows$baseline_ln_ic50 - rows$gdsc2_ln_ic50
    correlation <- if (sd(rows$ridge_ln_ic50) > 0 && sd(rows$gdsc2_ln_ic50) > 0) {
      cor(rows$ridge_ln_ic50, rows$gdsc2_ln_ic50)
    } else {
      NA_real_
    }
    data.frame(
      drug_id = id, drug_name = rows$drug_name[1L], n = nrow(rows),
      ridge_rmse = rmse(ridge_error), baseline_rmse = rmse(baseline_error),
      ridge_mae = mean(abs(ridge_error)), baseline_mae = mean(abs(baseline_error)),
      ridge_pearson_r = correlation, n_in_tested_range = sum(in_range),
      ridge_rmse_in_range = if (any(in_range)) rmse(ridge_error[in_range]) else NA_real_,
      baseline_rmse_in_range = if (any(in_range)) rmse(baseline_error[in_range]) else NA_real_
    )
  }))

  # Refit for future prediction after estimating performance on held-out lines.
  lambda <- tune_lambda(expression, y, folds, candidates)
  preprocessing <- fit_expression_preprocessing(expression)
  x <- transform_expression(expression, preprocessing)
  system <- ridge_system(x, y)
  coefficients <- crossprod(x, ridge_weights(system, lambda)) / ncol(x)
  dimnames(coefficients) <- list(preprocessing$gene_ids, drugs$drug_id)
  list(
    metrics = metrics,
    out_of_fold = out_of_fold,
    folds = data.frame(samples, fold = folds),
    fold_details = do.call(rbind, fold_details),
    seed = seed,
    lambda_candidates = candidates,
    final_model = list(
      preprocessing = preprocessing,
      coefficients = coefficients,
      intercept = system$response_mean,
      lambda = lambda
    )
  )
}

# Aligned GDSC2 panel and neural-network benchmark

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

fit_network_preprocessing <- function(expression, y, n_components) {
  gene <- fit_expression_preprocessing(expression)
  scaled <- transform_expression(expression, gene)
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

tune_network_decay <- function(expression, y, folds, candidates, n_components,
                               hidden_units, seed) {
  squared_error <- numeric(length(candidates))
  for (fold in sort(unique(folds))) {
    train <- folds != fold
    prep <- fit_network_preprocessing(expression[train, , drop = FALSE], y[train, , drop = FALSE],
                                      n_components)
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
    output_dir = file.path(gdsc2_models_dir, "drug_response"), seed = 20261116L) {
  if (!requireNamespace("nnet", quietly = TRUE)) stop("Install the R package nnet.")
  models <- gdsc2_models_dir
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
  ridge_result <- evaluate_gdsc2_ridge(data, seed = seed)
  folds <- ridge_result$folds$fold
  nn_prediction <- matrix(NA_real_, nrow(y), ncol(y), dimnames = dimnames(y))
  network_folds <- vector("list", 5L)
  for (fold in seq_len(5L)) {
    train <- folds != fold
    inner <- make_grouped_folds(groups[train], k = 4L, seed = seed + fold)
    x_train <- x[train, , drop = FALSE]
    y_train <- y[train, , drop = FALSE]
    decay <- tune_network_decay(x_train, y_train, inner, decay_candidates,
                                n_components, hidden_units, seed + 50L * fold)
    prep <- fit_network_preprocessing(x_train, y_train, n_components)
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
  final_decay <- tune_network_decay(x, y, folds, decay_candidates, n_components,
                                    hidden_units, seed + 500L)
  final_prep <- fit_network_preprocessing(x, y, n_components)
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

train_gdsc2_ridge <- function(output_dir = file.path(gdsc2_models_dir, "drug_response")) {
  input <- readRDS(file.path(gdsc2_models_dir, "drug_response", "gdsc2_drug_response_training_data.rds"))
  result <- evaluate_gdsc2_ridge(input)
  dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
  saveRDS(result, file.path(output_dir, "gdsc2_ridge_results.rds"))
  write.csv(result$metrics, file.path(output_dir, "gdsc2_ridge_metrics.csv"), row.names = FALSE)
  print(result$metrics, digits = 4L, row.names = FALSE)
  invisible(result)
}

# Tumor drug-response predictions and Hallmark associations

study_sign_flip_p <- function(study_rho) {
  # Enumerate all sign patterns for the 13 study correlations. This two-sided
  # test assumes independent, sign-symmetric study correlations under the null.
  signs <- as.matrix(expand.grid(rep(list(c(-1, 1)), ncol(study_rho))))
  observed <- abs(rowSums(study_rho))
  p <- numeric(nrow(study_rho))
  # Process pairs in blocks to keep the permutation matrix small.
  for (first in seq.int(1L, nrow(study_rho), by = 100L)) {
    ix <- seq.int(first, min(first + 99L, nrow(study_rho)))
    permuted <- abs(signs %*% t(study_rho[ix, , drop = FALSE]))
    p[ix] <- colMeans(sweep(permuted, 2L, observed[ix] - 1e-12, ">="))
  }
  p
}

run_tumor_hallmark_associations <- function(
    output_dir = file.path(gdsc2_models_dir, "outputs",
                           "tumor_drug_response_crc_1000")) {
  models_dir <- gdsc2_models_dir
  fit <- readRDS(file.path(models_dir, "drug_response", "gdsc2_aligned_69_models.rds"))
  alignment <- readRDS(file.path(models_dir, "celligner_crc_1000_logcpm.rds"))
  scores <- read.csv(file.path(models_dir, "outputs", "ssgsea_crc_1000",
                               "ssgsea_hallmark_crc_1000.csv"),
                     check.names = FALSE, stringsAsFactors = FALSE)
  tumor_expression <- alignment$aligned$tumor
  samples <- alignment$samples$tumor
  gsm <- rownames(tumor_expression)

  stopifnot(nrow(tumor_expression) == 1000L, !anyDuplicated(gsm),
            !anyDuplicated(samples$gsm), !anyDuplicated(scores$gsm),
            setequal(gsm, samples$gsm), setequal(gsm, scores$gsm))
  gse <- samples$gse[match(gsm, samples$gsm)]
  hallmarks <- as.matrix(scores[match(gsm, scores$gsm), names(scores) != "gsm"])
  stopifnot(all(grepl("^GSE[0-9]+$", gse)), length(unique(gse)) == 13L,
            ncol(hallmarks) == 50L, !anyDuplicated(colnames(hallmarks)),
            all(startsWith(colnames(hallmarks), "HALLMARK_")), all(is.finite(hallmarks)))

  predicted <- predict_gdsc2_aligned_neural_net(fit$neural_net, tumor_expression)
  drug_ids <- colnames(predicted)
  drug_names <- fit$metrics$drug_name[match(drug_ids, fit$metrics$drug_id)]
  stopifnot(identical(rownames(predicted), gsm), length(drug_ids) == 69L,
            !anyDuplicated(drug_ids), !anyNA(drug_names), !anyDuplicated(drug_names),
            all(is.finite(predicted)))

  by_study <- split(seq_along(gsm), gse)
  # Correlate ranks within each GSE. Give each study equal weight in the mean.
  study_rho <- vapply(by_study, function(ix) {
    as.vector(cor(hallmarks[ix, , drop = FALSE], predicted[ix, , drop = FALSE],
                  method = "spearman"))
  }, numeric(ncol(hallmarks) * ncol(predicted)))
  stopifnot(all(is.finite(study_rho)))
  p <- study_sign_flip_p(study_rho)
  associations <- expand.grid(hallmark = colnames(hallmarks), drug_id = drug_ids,
                              KEEP.OUT.ATTRS = FALSE, stringsAsFactors = FALSE)
  associations$drug_name <- drug_names[match(associations$drug_id, drug_ids)]
  associations$n_tumors <- length(gsm)
  associations$n_studies <- length(by_study)
  associations$mean_within_gse_spearman_rho <- rowMeans(study_rho)
  associations$pooled_spearman_rho <- as.vector(cor(hallmarks, predicted, method = "spearman"))
  associations$n_studies_negative <- rowSums(study_rho < 0)
  associations$n_studies_positive <- rowSums(study_rho > 0)
  associations$study_sign_flip_p <- p
  associations$bh_fdr <- p.adjust(p, method = "BH")
  colnames(study_rho) <- paste0("rho_", names(by_study))
  associations <- cbind(associations, study_rho)
  associations <- associations[order(associations$bh_fdr,
                                     -abs(associations$mean_within_gse_spearman_rho)), ]

  colnames(predicted) <- drug_names
  predictions <- data.frame(gsm = gsm, gse = gse, predicted, check.names = FALSE)
  dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
  write.csv(predictions, file.path(output_dir, "predicted_ln_ic50_crc_1000.csv"),
            row.names = FALSE, fileEncoding = "UTF-8")
  write.csv(associations, file.path(output_dir, "hallmark_drug_associations.csv"),
            row.names = FALSE, fileEncoding = "UTF-8")
  message(sprintf("Predicted %d drug responses in each of %d tumors from %d GSE studies.",
                  ncol(predicted), nrow(predicted), length(by_study)))
  message(sprintf("Tested %d pairs. %d had BH FDR < 0.05.",
                  nrow(associations), sum(associations$bh_fdr < .05)))
  invisible(associations)
}

# App data exports

export_prediction_benchmark <- function(app_src) {
  fit <- readRDS(file.path(gdsc2_models_dir, "drug_response", "gdsc2_aligned_69_models.rds"))
  celligner <- readRDS(file.path(gdsc2_models_dir, "celligner_crc_1000_logcpm.rds"))
  alignment <- celligner$aligned

  summary_for <- function(model) {
    row <- fit$summary[fit$summary$model == model, ]
    stopifnot(nrow(row) == 1L)
    list(meanRmse = row$mean_drug_rmse, meanMae = row$mean_drug_mae,
         meanSpearman = row$mean_within_line_spearman, topDrugCorrect = row$top_drug_correct,
         cellLineCount = row$n_lines)
  }

  metrics <- fit$metrics
  samples <- fit$folds
  predictions <- fit$out_of_fold
  stopifnot(!anyDuplicated(metrics$drug_id), !anyDuplicated(samples$depmap_model_id),
            !anyDuplicated(predictions[c("depmap_model_id", "drug_id")]),
            nrow(predictions) == nrow(metrics) * nrow(samples),
            all(predictions$response_source == "GDSC2"),
            all(is.finite(predictions$gdsc2_ln_ic50)), all(is.finite(predictions$ridge_ln_ic50)),
            all(is.finite(predictions$neural_net_ln_ic50)),
            !anyNA(predictions$ic50_outside_tested_range))

  drugs <- data.frame(id = metrics$drug_id, name = metrics$drug_name, sampleCount = metrics$n,
                      inRangeCount = metrics$n_in_tested_range, ridgeRmse = metrics$ridge_rmse,
                      ridgeMae = metrics$ridge_mae, neuralNetRmse = metrics$neural_net_rmse,
                      neuralNetMae = metrics$neural_net_mae)
  cell_lines <- lapply(seq_len(nrow(samples)), function(index) {
    sample <- samples[index, ]
    values <- predictions[predictions$depmap_model_id == sample$depmap_model_id, ]
    stopifnot(setequal(values$drug_id, drugs$id), all(values$fold == sample$fold))
    values <- values[match(drugs$id, values$drug_id), ]
    list(id = sample$depmap_model_id, name = sample$model_name, fold = sample$fold,
         responses = data.frame(drugId = values$drug_id, measured = values$gdsc2_ln_ic50,
                                ridge = values$ridge_ln_ic50, neuralNet = values$neural_net_ln_ic50,
                                inTestedRange = !values$ic50_outside_tested_range))
  })

  snapshot <- list(
    alignment = list(tumorCount = nrow(alignment$tumor), cellLineCount = nrow(alignment$cell_line),
                     geneCount = ncol(alignment$cell_line)),
    folds = fit$settings$outer_folds,
    components = fit$settings$n_components,
    summary = list(neuralNet = summary_for("neural_net"), ridge = summary_for("ridge")),
    drugs = drugs,
    cellLines = cell_lines
  )

  output <- file.path(app_src, "predictionBenchmarkData.ts")
  # Write the large arrays one record per line to keep the generated snapshot diffable.
  encode <- function(value) jsonlite::toJSON(value, auto_unbox = TRUE, digits = NA)
  array_lines <- function(records) {
    lines <- vapply(records, encode, character(1L))
    paste0("    ", lines, c(rep(",", length(lines) - 1L), ""))
  }
  writeLines(c(
    "// Generated from the saved GDSC2 benchmark by run_gdsc2_drug_response.R.",
    "import type {PredictionBenchmark} from './predictionBenchmarkTypes';",
    "",
    "export const predictionBenchmark: PredictionBenchmark = {",
    paste0("  alignment: ", encode(snapshot$alignment), ","),
    paste0("  folds: ", snapshot$folds, ","),
    paste0("  components: ", snapshot$components, ","),
    paste0("  summary: ", encode(snapshot$summary), ","),
    "  drugs: [", array_lines(split(drugs, seq_len(nrow(drugs))) |> lapply(as.list)), "  ],",
    "  cellLines: [", array_lines(cell_lines), "  ],",
    "};"
  ), output, useBytes = TRUE)

  # The published figure uses one PCA basis fitted to the original log-CPM profiles.
  before <- rbind(celligner$log_cpm$tumor, celligner$log_cpm$cell_line)
  after <- rbind(alignment$tumor, alignment$cell_line)
  stopifnot(identical(dimnames(before), dimnames(after)), !anyDuplicated(rownames(before)))
  pca <- prcomp(before, center = TRUE, scale. = FALSE, rank. = 2L)
  is_line <- rownames(before) %in% rownames(alignment$cell_line)
  # Orient the arbitrary PCA signs as in the original figure (lines right and below).
  direction <- sign(colMeans(pca$x[is_line, , drop = FALSE])) * c(1, -1)
  stopifnot(all(direction != 0))
  original <- sweep(pca$x, 2, direction, "*")
  adjusted <- sweep(predict(pca, after), 2, direction, "*")
  names_for_lines <- with(celligner$samples$cell_line, setNames(model_name, sanger_model_id))
  line_names <- unname(names_for_lines[rownames(before)])
  stopifnot(identical(!is.na(line_names), is_line), all(is.finite(original)), all(is.finite(adjusted)))
  alignment_plot <- list(
    variance = 100 * pca$sdev[1:2]^2 / sum(pca$sdev^2),
    samples = data.frame(id = rownames(before), lineName = line_names,
                         beforeX = original[, 1], beforeY = original[, 2],
                         afterX = adjusted[, 1], afterY = adjusted[, 2], row.names = NULL)
  )
  jsonlite::write_json(alignment_plot, file.path(app_src, "assets", "prediction-alignment.json"),
                       dataframe = "rows", digits = 5, auto_unbox = TRUE)
}

export_tumor_results <- function(app_src) {
  outputs <- file.path(gdsc2_models_dir, "outputs")
  results <- file.path(outputs, "tumor_drug_response_crc_1000")
  read_export_csv <- function(path) {
    read.csv(path, check.names = FALSE, stringsAsFactors = FALSE, fileEncoding = "UTF-8-BOM")
  }
  predictions <- read_export_csv(file.path(results, "predicted_ln_ic50_crc_1000.csv"))
  scores <- read_export_csv(file.path(outputs, "ssgsea_crc_1000", "ssgsea_hallmark_crc_1000.csv"))
  tests <- read_export_csv(file.path(results, "hallmark_drug_associations.csv"))

  if (!nrow(predictions) || anyNA(predictions$gsm) || anyDuplicated(predictions$gsm) ||
      anyDuplicated(scores$gsm) || !setequal(predictions$gsm, scores$gsm)) {
    stop("Predictions and pathway scores require the same unique GSM IDs.")
  }

  pathways <- sort(setdiff(names(scores), "gsm"), method = "radix")
  drugs <- sort(setdiff(names(predictions), c("gsm", "gse")), method = "radix")
  studies <- unique(predictions$gse)
  stopifnot(all(grepl("^GSE[0-9]+$", studies)))
  studies <- studies[order(as.integer(sub("^GSE", "", studies)))]

  predictions <- predictions[order(predictions$gsm, method = "radix"), , drop = FALSE]
  scores <- scores[match(predictions$gsm, scores$gsm), , drop = FALSE]
  prediction_matrix <- as.matrix(predictions[, drugs, drop = FALSE])
  score_matrix <- as.matrix(scores[, pathways, drop = FALSE])
  stopifnot(all(is.finite(prediction_matrix)), all(is.finite(score_matrix)))
  samples <- lapply(seq_len(nrow(predictions)), function(index) {
    list(gsm = predictions$gsm[index], gse = predictions$gse[index],
         predictions = I(unname(prediction_matrix[index, ])),
         scores = I(unname(score_matrix[index, ])))
  })

  by_drug <- split(tests, tests$drug_name)
  if (!setequal(names(by_drug), drugs) || anyNA(tests$drug_name) ||
      !all(tests$n_tumors == nrow(predictions)) || !all(tests$n_studies == length(studies))) {
    stop("Hallmark associations have unexpected drugs or cohort sizes.")
  }
  associations <- setNames(lapply(drugs, function(drug) {
    rows <- by_drug[[drug]]
    if (anyDuplicated(rows$hallmark) || !setequal(rows$hallmark, pathways)) {
      stop("Missing or duplicate Hallmark associations for ", drug, ".")
    }
    rows <- rows[match(pathways, rows$hallmark), , drop = FALSE]
    study_rho <- as.matrix(rows[, paste0("rho_", studies), drop = FALSE])
    stopifnot(all(is.finite(study_rho)), all(is.finite(rows$mean_within_gse_spearman_rho)),
              all(is.finite(rows$bh_fdr)))
    setNames(lapply(seq_along(pathways), function(index) {
      list(rho = rows$mean_within_gse_spearman_rho[index], q = rows$bh_fdr[index],
           byStudy = I(unname(study_rho[index, ])))
    }), pathways)
  }), drugs)
  payload <- list(studies = I(studies), drugs = I(drugs), pathways = I(pathways),
                  samples = samples, associations = associations)
  jsonlite::write_json(payload, file.path(app_src, "assets", "tumor-results.json"),
                       auto_unbox = TRUE, digits = NA)
}

export_gdsc2_app_data <- function(app_src = file.path(gdsc2_project_dir, "app", "src")) {
  if (!requireNamespace("jsonlite", quietly = TRUE)) stop("Install jsonlite to export app data.")
  assets_dir <- file.path(app_src, "assets")
  dir.create(assets_dir, recursive = TRUE, showWarnings = FALSE)
  staging <- tempfile(pattern = "gdsc2-app-export-", tmpdir = app_src)
  dir.create(file.path(staging, "assets"), recursive = TRUE)
  on.exit(unlink(staging, recursive = TRUE), add = TRUE)
  export_prediction_benchmark(staging)
  export_tumor_results(staging)
  files <- c("predictionBenchmarkData.ts", file.path("assets", c("prediction-alignment.json", "tumor-results.json")))
  for (name in files) {
    if (!file.rename(file.path(staging, name), file.path(app_src, name))) {
      stop("Could not publish ", file.path(app_src, name), ".")
    }
  }
  message("Updated the Drug response prediction and Tumor results app data.")
  invisible(file.path(app_src, files))
}

run_gdsc2_drug_response <- function(args = commandArgs(trailingOnly = TRUE)) {
  usage <- paste(
    "Usage: Rscript run_gdsc2_drug_response.R [train | hallmark | export | all | --ridge-only]",
    "  train         Fit the neural network and 69 ridge models (default).",
    "  hallmark      Predict tumor responses and test Hallmark associations using saved models.",
    "  export        Refresh the app assets from saved analysis outputs.",
    "  all           Train the models, run the Hallmark analysis, and export app data.",
    "  --ridge-only  Run the separate three-drug ridge benchmark.",
    sep = "\n"
  )
  if (!length(args)) args <- "train"
  if (length(args) != 1L) stop(usage)
  switch(args[[1L]],
    "--help" = cat(usage, "\n", sep = ""),
    train = train_gdsc2_aligned_neural_net(),
    hallmark = run_tumor_hallmark_associations(),
    export = export_gdsc2_app_data(),
    all = {
      train_gdsc2_aligned_neural_net()
      run_tumor_hallmark_associations()
      export_gdsc2_app_data()
    },
    "--ridge-only" = train_gdsc2_ridge(),
    stop(usage)
  )
}

if (sys.nframe() == 0L) run_gdsc2_drug_response()
