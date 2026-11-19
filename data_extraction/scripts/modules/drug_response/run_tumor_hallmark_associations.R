# Run with Rscript, or source this file and call run_tumor_hallmark_associations().
# Uses the saved model and Celligner profiles without fitting either again.

hallmark_analysis_dir <- local({
  files <- Filter(Negate(is.null), lapply(sys.frames(), function(frame) frame$ofile))
  arg <- grep("^--file=", commandArgs(FALSE), value = TRUE)
  path <- if (length(files)) tail(files, 1L)[[1L]] else sub("^--file=", "", arg[1L])
  if (is.na(path) || path == "-") getwd() else dirname(normalizePath(path, mustWork = TRUE))
})
hallmark_models_dir <- file.path(dirname(dirname(dirname(hallmark_analysis_dir))), "data_load_raw", "Models")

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
    output_dir = file.path(hallmark_models_dir, "outputs",
                           "tumor_drug_response_crc_1000")) {
  models_dir <- hallmark_models_dir
  source(file.path(hallmark_analysis_dir, "train_gdsc2_aligned_neural_net.R"),
         local = environment())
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

if (sys.nframe() == 0L) run_tumor_hallmark_associations()
