# Usage: Rscript normalize_pilot_deseq2.R <counts.h5> <sample_manifest.csv> <output_dir> [R_library]
args <- commandArgs(trailingOnly = TRUE)
if (!length(args) %in% c(3L, 4L)) {
    stop("Supply the H5 path, sample manifest, output directory, and optionally an R library path.")
}
if (length(args) == 4L) .libPaths(c(args[4], .libPaths()))

suppressPackageStartupMessages(library(ggplot2))

h5_path <- args[1]
output_dir <- args[3]
expected_pairs <- c(GSE95132 = 10L, GSE137327 = 9L, GSE144259 = 3L, GSE164541 = 5L)
studies <- names(expected_pairs)
groups <- c("adjacent_normal", "primary_tumor")
group_labels <- c(adjacent_normal = "Adjacent normal", primary_tumor = "Primary tumor")
# The GEO study designs document matching; the GSM titles identify the patients.
patient_pattern <- c(
    GSE95132 = "^.*\\bpatient\\s*#\\s*([0-9]+)\\s*$",
    GSE137327 = "^.*\\bNo\\.\\s*([0-9]+)\\s*$",
    GSE144259 = "^CRC([0-9]+)[NT]$",
    GSE164541 = "^.*\\bpatient\\s*([0-9]+)\\s*\\[P[NT][0-9]+\\]$"
)
epcam_id <- "NCBIGene:4072"

samples <- data.table::fread(
    args[2], encoding = "UTF-8", colClasses = "character", data.table = FALSE,
    select = c("gse", "gsm", "h5_column_1based", "pilot_candidate", "pilot_group", "sample_title")
)
pilot <- samples[which(tolower(samples$pilot_candidate) == "true" & samples$gse %in% studies), ]
pilot$h5_column_1based <- as.integer(pilot$h5_column_1based)
pilot <- pilot[order(pilot$h5_column_1based), ]
h5_columns <- pilot$h5_column_1based
stopifnot(
    nrow(pilot) == 2L * sum(expected_pairs), setequal(pilot$gse, studies),
    all(pilot$pilot_group %in% groups), !anyDuplicated(pilot$gsm),
    !anyNA(h5_columns), !anyDuplicated(h5_columns)
)

read_axis <- function(key) as.vector(rhdf5::h5read(h5_path, key, native = TRUE))
gsm_axis <- read_axis("gsm")
gene_axis <- read_axis("genes")
source_files <- read_axis("sample_metadata/source_file")[h5_columns]
stopifnot(
    all(h5_columns >= 1L & h5_columns <= length(gsm_axis)),
    identical(gsm_axis[h5_columns], pilot$gsm),
    identical(read_axis("sample_metadata/gse")[h5_columns], pilot$gse),
    all(read_axis("sample_metadata/organism")[h5_columns] == "Homo sapiens"),
    all(read_axis("sample_metadata/origin")[h5_columns] == "ncbi_generated"),
    all(read_axis("sample_metadata/count_type")[h5_columns] == "integer_raw"),
    all(source_files == paste0(pilot$gse, "_raw_counts_GRCh38.p13_NCBI.tsv.gz")),
    !anyDuplicated(gene_axis)
)

raw_counts <- rhdf5::h5read(h5_path, "counts", index = list(NULL, h5_columns), native = TRUE)
stopifnot(identical(dim(raw_counts), c(length(gene_axis), nrow(pilot))))
# The combined H5 pads inputs with NaN at genes absent from their source matrix.
measured_in <- rowSums(is.finite(raw_counts))
stopifnot(all(measured_in %in% c(0L, nrow(pilot))))
measured_genes <- measured_in == nrow(pilot)
raw_counts <- raw_counts[measured_genes, , drop = FALSE]
gene_ids <- gene_axis[measured_genes]
stopifnot(
    epcam_id %in% gene_ids, all(grepl("^NCBIGene:[0-9]+$", gene_ids)),
    all(raw_counts >= 0 & raw_counts == trunc(raw_counts)),
    all(colSums(raw_counts) > 0)
)
dimnames(raw_counts) <- list(gene_ids, pilot$gsm)

normalized_counts <- raw_counts
size_factors <- numeric(nrow(pilot))
patient <- character(nrow(pilot))

for (study in studies) {
    columns <- which(pilot$gse == study)
    titles <- pilot$sample_title[columns]
    pattern <- patient_pattern[[study]]
    stopifnot(all(grepl(pattern, titles, ignore.case = TRUE, perl = TRUE)))
    patient_ids <- sub(pattern, "\\1", titles, ignore.case = TRUE, perl = TRUE)
    patient_numbers <- as.integer(patient_ids)
    observed_patients <- sort(unique(patient_numbers))
    stopifnot(
        !anyNA(patient_numbers), length(observed_patients) == expected_pairs[[study]],
        all(table(patient_numbers, factor(pilot$pilot_group[columns], levels = groups)) == 1L)
    )
    patient[columns] <- patient_ids

    # This is descriptive normalization. No differential expression model is fitted.
    study_counts <- raw_counts[, columns, drop = FALSE]
    study_factors <- DESeq2::estimateSizeFactorsForMatrix(study_counts, type = "ratio")
    stopifnot(all(is.finite(study_factors) & study_factors > 0))
    size_factors[columns] <- study_factors
    normalized_counts[, columns] <- sweep(study_counts, 2L, study_factors, FUN = "/")
}

epcam <- data.frame(
    gse = pilot$gse, gsm = pilot$gsm, patient = patient, sample_type = pilot$pilot_group,
    sample_title = pilot$sample_title, h5_column_1based = h5_columns, source_file = source_files,
    gene_id = epcam_id, raw_count = as.vector(raw_counts[epcam_id, ]), size_factor = size_factors,
    normalized_count = as.vector(normalized_counts[epcam_id, ])
)
epcam$log2_normalized_count_plus_1 <- log2(epcam$normalized_count + 1)
plot_data <- transform(epcam, tissue = factor(sample_type, levels = groups),
                       study = factor(gse, levels = studies),
                       pair = interaction(gse, patient, drop = TRUE))

# Spread points within each tissue group, using the same offset for both samples of a pair.
set.seed(1)
pair_offsets <- sample(seq(-0.20, 0.20, length.out = nlevels(plot_data$pair)))
plot_data$plot_x <- as.integer(plot_data$tissue) + pair_offsets[as.integer(plot_data$pair)]
study_colors <- c(GSE95132 = "#215E9A", GSE137327 = "#A44718", GSE144259 = "#7544A2", GSE164541 = "#087D68")
study_shapes <- c(GSE95132 = 21, GSE137327 = 24, GSE144259 = 22, GSE164541 = 23)

epcam_plot <- ggplot(plot_data, aes(x = plot_x, y = log2_normalized_count_plus_1)) +
    geom_line(aes(group = pair, color = study), alpha = 0.34, linewidth = 0.52, show.legend = FALSE) +
    geom_point(aes(fill = study, shape = study), size = 3.2, color = "white", stroke = 0.4) +
    scale_color_manual(values = study_colors) +
    scale_fill_manual(name = "GEO study", values = study_colors) +
    scale_shape_manual(name = "GEO study", values = study_shapes) +
    scale_x_continuous(limits = c(0.65, 2.35), breaks = seq_along(groups),
                       labels = unname(group_labels[groups]), expand = expansion(add = 0)) +
    scale_y_continuous(breaks = scales::breaks_width(2), expand = expansion(mult = c(0.08, 0.10))) +
    labs(
        title = "EPCAM expression across four CRC studies",
        subtitle = "54 bulk RNA-seq samples from 27 patients",
        x = NULL, y = "log2(DESeq2 normalized count + 1)",
        caption = paste("Lines connect matched samples from the same patient.",
                        "DESeq2 size factors were estimated separately for each study.")
    ) +
    theme_minimal(base_size = 12) +
    theme(
        plot.title.position = "plot", plot.caption.position = "plot",
        plot.title = element_text(size = 22, face = "bold", color = "#162331", margin = margin(b = 7)),
        plot.subtitle = element_text(size = 12, color = "#42566A", margin = margin(b = 7)),
        plot.caption = element_text(size = 9.5, color = "#42566A", hjust = 0, margin = margin(t = 11)),
        axis.title.y = element_text(color = "#162331", margin = margin(r = 12)),
        axis.text.x = element_text(size = 12, face = "bold", color = "#162331", margin = margin(t = 9)),
        axis.text.y = element_text(color = "#42566A"),
        axis.line.x = element_line(color = "#C3CFDA", linewidth = 0.45),
        panel.grid.major.x = element_blank(), panel.grid.minor = element_blank(),
        panel.grid.major.y = element_line(color = "#E5EBF0", linewidth = 0.45),
        legend.position = "top", legend.justification = "left",
        legend.margin = margin(t = 0, r = 0, b = 5, l = 0),
        plot.margin = margin(t = 19, r = 24, b = 15, l = 17)
    )

dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
ggsave(file.path(output_dir, "epcam_tumor_vs_adjacent_normal.png"), epcam_plot,
       device = ragg::agg_png, width = 11, height = 5.65, dpi = 180, bg = "white")
data.table::fwrite(epcam, file.path(output_dir, "epcam_pilot_samples.csv"))
data.table::fwrite(cbind(gene_id = gene_ids, as.data.frame(normalized_counts)),
                   file.path(output_dir, "pilot_deseq2_normalized_counts.tsv.gz"),
                   sep = "\t", compress = "gzip")

cat(sprintf("DESeq2 %s normalized %d genes across %d samples in %d studies.\n",
            packageVersion("DESeq2"), nrow(normalized_counts), ncol(normalized_counts), length(studies)))
print(table(epcam$gse, epcam$sample_type))
