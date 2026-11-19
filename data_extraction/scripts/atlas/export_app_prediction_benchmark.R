# Run with Rscript scripts/atlas/export_app_prediction_benchmark.R from data_extraction.
# Exports the saved benchmark for the atlas.
if (!requireNamespace("jsonlite", quietly = TRUE)) stop("Install jsonlite to export the benchmark.")

models_dir <- file.path("data_load_raw", "Models")
fit <- readRDS(file.path(models_dir, "drug_response", "gdsc2_aligned_69_models.rds"))
celligner <- readRDS(file.path(models_dir, "celligner_crc_1000_logcpm.rds"))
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

output <- file.path("app", "src", "predictionBenchmarkData.ts")
# Write the large arrays one record per line to keep the generated snapshot diffable.
encode <- function(value) jsonlite::toJSON(value, auto_unbox = TRUE, digits = NA)
array_lines <- function(records) {
  lines <- vapply(records, encode, character(1L))
  paste0("    ", lines, c(rep(",", length(lines) - 1L), ""))
}
writeLines(c(
  "// Generated from the saved GDSC2 benchmark by export_app_prediction_benchmark.R.",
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
jsonlite::write_json(alignment_plot, file.path("app", "src", "assets", "prediction-alignment.json"),
                     dataframe = "rows", digits = 5, auto_unbox = TRUE)
