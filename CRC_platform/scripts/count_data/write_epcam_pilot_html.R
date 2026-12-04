# Usage: Rscript write_epcam_pilot_html.R <epcam_samples.csv> <plot.html> [R_library]
args <- commandArgs(trailingOnly = TRUE)
if (!length(args) %in% c(2L, 3L)) {
    stop("Supply the EPCAM sample CSV, output HTML path, and optionally an R library path.")
}
if (length(args) == 3L) .libPaths(c(args[3], .libPaths()))

template_dir <- dirname(sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE)))
template <- readLines(file.path(template_dir, "epcam_pilot_plot.template.html"), encoding = "UTF-8")
fields <- c("gse", "gsm", "patient", "sample_type", "gene_id", "raw_count", "normalized_count")
samples <- data.table::fread(
    args[1], encoding = "UTF-8", select = fields, data.table = FALSE,
    colClasses = list(character = c("gse", "gsm", "patient", "sample_type", "gene_id"))
)
sample_types <- c("adjacent_normal", "primary_tumor")
stopifnot(
    nrow(samples) == 54L, !anyNA(samples), !anyDuplicated(samples$gsm),
    length(unique(samples$gse)) == 4L, all(samples$gene_id == "NCBIGene:4072"),
    all(grepl("^GSE[0-9]+$", samples$gse)), all(grepl("^GSM[0-9]+$", samples$gsm)),
    all(grepl("^[0-9]+$", samples$patient)), all(samples$sample_type %in% sample_types),
    all(is.finite(samples$raw_count) & samples$raw_count >= 0 & samples$raw_count == trunc(samples$raw_count)),
    all(is.finite(samples$normalized_count) & samples$normalized_count >= 0)
)
pair_key <- interaction(samples$gse, samples$patient, drop = TRUE)
pair_counts <- table(pair_key, factor(samples$sample_type, levels = sample_types))
stopifnot(nrow(pair_counts) == 27L, all(pair_counts == 1L))

# Embed the Plotly.js bundle shipped with the installed R package for offline use.
bundle <- system.file("htmlwidgets", "lib", "plotlyjs", "plotly-latest.min.js", package = "plotly")
if (!nzchar(bundle)) stop("The installed R plotly package must provide Plotly.js.")
plotly_source <- gsub("[\r\n]", "", jsonlite::base64_enc(readBin(bundle, "raw", n = file.size(bundle))))
plotly_slot <- which(trimws(template) == "<!-- PLOTLY -->")
data_slot <- which(trimws(template) == "<!-- SAMPLES -->")
stopifnot(length(plotly_slot) == 1L, length(data_slot) == 1L)
template[plotly_slot] <- paste0('<script src="data:application/javascript;base64,', plotly_source, '"></script>')
template[data_slot] <- jsonlite::toJSON(samples[setdiff(fields, "gene_id")], dataframe = "rows", digits = NA)

dir.create(dirname(args[2]), recursive = TRUE, showWarnings = FALSE)
staged <- tempfile(pattern = "epcam-plot-", tmpdir = dirname(args[2]), fileext = ".html")
tryCatch({
    writeLines(template, staged, useBytes = TRUE)
    if (!file.rename(staged, args[2])) stop("Could not save the completed plot.")
}, finally = unlink(staged))
cat(sprintf("Wrote an interactive plot of %d EPCAM samples and %d matched pairs.\n",
            nrow(samples), nrow(pair_counts)))
