# Train and evaluate one RNA-only ridge model per GDSC2 drug using base R.
# Run with Rscript or source this file from RStudio.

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

script_file <- if (sys.nframe() > 0L) {
  sys.frame(1L)$ofile
} else {
  sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE))
}
# Modules can set this binding in their source environment to reuse the
# ridge evaluation without running the standalone three-drug workflow.
if (length(script_file) == 1L && !identical(get0("gdsc2_ridge_autorun", inherits = FALSE), FALSE)) {
  script_dir <- dirname(normalizePath(script_file, mustWork = TRUE))
  output_dir <- file.path(dirname(dirname(dirname(script_dir))), "data_load_raw", "Models", "drug_response")
  input <- readRDS(file.path(output_dir, "gdsc2_drug_response_training_data.rds"))
  result <- evaluate_gdsc2_ridge(input)
  saveRDS(result, file.path(output_dir, "gdsc2_ridge_results.rds"))
  write.csv(result$metrics, file.path(output_dir, "gdsc2_ridge_metrics.csv"), row.names = FALSE)
  print(result$metrics, digits = 4L, row.names = FALSE)
}
