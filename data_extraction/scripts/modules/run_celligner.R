# Run with Rscript run_celligner.R [INPUT_RDS [OUTPUT_RDS]], or source
# this file in RStudio and call run_crc_celligner().

celligner_module_dir <- local({
  files <- Filter(Negate(is.null), lapply(sys.frames(), function(frame) frame$ofile))
  arg <- grep("^--file=", commandArgs(FALSE), value = TRUE)
  path <- if (length(files)) tail(files, 1L)[[1L]] else sub("^--file=", "", arg[1L])
  if (is.na(path) || path == "-") getwd() else dirname(normalizePath(path, mustWork = TRUE))
})
celligner_module_models_dir <- file.path(dirname(dirname(celligner_module_dir)), "data_load_raw", "Models")

run_crc_celligner <- function(
    input_rds = file.path(celligner_module_models_dir, "celligner_crc_1000_input.rds"),
    output_file = NULL, max_genes = 2500L) {
  alignment <- new.env()
  source(file.path(celligner_module_dir, "run_celligner_logcpm.R"), local = alignment)
  alignment$run_celligner_logcpm(input_rds = input_rds, output_file = output_file, max_genes = max_genes)
}

if (sys.nframe() == 0L) {
  args <- commandArgs(trailingOnly = TRUE)
  if (length(args) > 2L) stop("Usage: Rscript run_celligner.R [INPUT_RDS [OUTPUT_RDS]]")
  names(args) <- c("input_rds", "output_file")[seq_along(args)]
  do.call(run_crc_celligner, as.list(args))
}
