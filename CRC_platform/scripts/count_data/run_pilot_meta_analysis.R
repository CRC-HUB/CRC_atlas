# Usage: Rscript run_pilot_meta_analysis.R qc|fit|pool <counts.h5> <pilot.csv> <output_dir> [R_library ...]
args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 4L || !args[1] %in% c("qc", "fit", "pool")) {
    stop("Supply qc, fit, or pool, followed by the H5, pilot CSV, output directory, and optional R libraries.")
}
if (length(args) > 4L) .libPaths(c(args[-seq_len(4L)], .libPaths()))

phase <- args[1]
h5_path <- normalizePath(args[2], winslash = "/", mustWork = TRUE)
pilot_path <- normalizePath(args[3], winslash = "/", mustWork = TRUE)
output_dir <- args[4]
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
output_path <- function(name) file.path(output_dir, name)

expected_pairs <- c(GSE95132 = 10L, GSE137327 = 9L, GSE144259 = 3L, GSE164541 = 5L)
studies <- names(expected_pairs)
tissues <- c("adjacent_normal", "primary_tumor")
n_genes <- 39376L
epcam_id <- "NCBIGene:4072"
coefficient <- "tissue_primary_tumor_vs_adjacent_normal"

write_csv <- function(table, name, compress = "none") {
    staged <- tempfile(tmpdir = output_dir)
    on.exit(unlink(staged))
    data.table::fwrite(table, staged, compress = compress)
    if (!file.rename(staged, output_path(name))) stop("Could not save ", name)
}

read_pilot <- function() {
    columns <- c("gse", "gsm", "patient", "sample_type", "h5_column_1based", "source_file", "raw_count")
    samples <- data.table::fread(
        pilot_path, encoding = "UTF-8", select = columns, data.table = FALSE,
        colClasses = list(character = c("gse", "gsm", "patient", "sample_type", "source_file"))
    )
    stopifnot(
        nrow(samples) == 2L * sum(expected_pairs), !anyNA(samples), !anyDuplicated(samples$gsm),
        setequal(samples$gse, studies), all(grepl("^GSM[0-9]+$", samples$gsm)),
        all(grepl("^[0-9]+$", samples$patient)), all(samples$sample_type %in% tissues)
    )
    read_axis <- function(name) as.vector(rhdf5::h5read(h5_path, name, native = TRUE))
    gsm_axis <- read_axis("gsm")
    h5_index <- match(samples$gsm, gsm_axis)
    stopifnot(!anyDuplicated(gsm_axis), !anyNA(h5_index), identical(h5_index, samples$h5_column_1based))
    samples <- samples[order(h5_index), , drop = FALSE]
    rownames(samples) <- samples$gsm
    h5_index <- samples$h5_column_1based
    stopifnot(
        identical(read_axis("sample_metadata/gse")[h5_index], samples$gse),
        all(read_axis("sample_metadata/organism")[h5_index] == "Homo sapiens"),
        all(read_axis("sample_metadata/origin")[h5_index] == "ncbi_generated"),
        all(read_axis("sample_metadata/count_type")[h5_index] == "integer_raw"),
        identical(read_axis("sample_metadata/source_file")[h5_index], samples$source_file),
        all(samples$source_file == paste0(samples$gse, "_raw_counts_GRCh38.p13_NCBI.tsv.gz"))
    )
    for (gse in studies) {
        group <- samples[samples$gse == gse, ]
        pairs <- table(group$patient, factor(group$sample_type, levels = tissues))
        stopifnot(nrow(pairs) == expected_pairs[[gse]], all(pairs == 1L))
    }

    genes <- read_axis("genes")
    raw <- rhdf5::h5read(h5_path, "counts", index = list(NULL, h5_index), native = TRUE)
    stopifnot(identical(dim(raw), c(length(genes), nrow(samples))), !any(is.infinite(raw)))
    measured_by <- rowSums(is.finite(raw))
    stopifnot(all(measured_by %in% c(0L, nrow(samples))))
    measured <- measured_by == nrow(samples)
    counts <- raw[measured, , drop = FALSE]
    gene_info <- data.frame(gene_id = genes[measured], gene_symbol = read_axis("gene_metadata/symbol")[measured])
    dimnames(counts) <- list(gene_info$gene_id, samples$gsm)
    stopifnot(
        nrow(counts) == n_genes, !anyDuplicated(gene_info$gene_id),
        all(grepl("^NCBIGene:[0-9]+$", gene_info$gene_id)),
        all(counts >= 0 & counts <= .Machine$integer.max & counts == trunc(counts)),
        all(colSums(counts) > 0), epcam_id %in% rownames(counts),
        gene_info$gene_symbol[match(epcam_id, gene_info$gene_id)] == "EPCAM",
        all(counts[epcam_id, ] == samples$raw_count)
    )
    fingerprint <- digest::digest(list(samples, counts, gene_info), algo = "sha256")
    list(samples = samples, counts = counts, genes = gene_info, fingerprint = fingerprint)
}

study_dataset <- function(pilot, gse) {
    samples <- pilot$samples[pilot$samples$gse == gse, , drop = FALSE]
    counts <- pilot$counts[, samples$gsm, drop = FALSE]
    samples$patient <- factor(samples$patient)
    samples$tissue <- factor(samples$sample_type, levels = tissues)
    model <- model.matrix(~ patient + tissue, samples)
    stopifnot(
        identical(rownames(samples), colnames(counts)), tail(colnames(model), 1L) == "tissueprimary_tumor",
        qr(model)$rank == ncol(model), nrow(model) > ncol(model)
    )
    dds <- DESeq2::DESeqDataSetFromMatrix(counts, samples, design = ~ patient + tissue)
    factors <- DESeq2::estimateSizeFactorsForMatrix(counts, type = "ratio")
    stopifnot(all(is.finite(factors) & factors > 0))
    DESeq2::sizeFactors(dds) <- factors
    dds
}

run_qc <- function(pilot) {
    sample_stats <- lapply(studies, function(gse) {
        dds <- study_dataset(pilot, gse)
        sample_info <- as.data.frame(SummarizedExperiment::colData(dds))
        counts <- DESeq2::counts(dds)
        transformed <- DESeq2::varianceStabilizingTransformation(dds, blind = TRUE)
        expression <- SummarizedExperiment::assay(transformed)
        variance <- apply(expression, 1L, var)
        top <- head(order(variance, decreasing = TRUE), 500L)
        pca <- prcomp(t(expression[top, , drop = FALSE]), rank. = 2L)
        explained <- 100 * pca$sdev^2 / sum(pca$sdev^2)
        stopifnot(identical(rownames(pca$x), sample_info$gsm), all(is.finite(explained[1:2])))
        data.frame(
            sample_info[c("gse", "gsm", "patient", "sample_type", "h5_column_1based")],
            library_size = colSums(counts), genes_detected = colSums(counts > 0),
            size_factor = as.vector(DESeq2::sizeFactors(dds)), pc1 = pca$x[, 1], pc2 = pca$x[, 2],
            pc1_variance_pct = explained[1], pc2_variance_pct = explained[2]
        )
    })
    sample_qc <- data.table::rbindlist(sample_stats)
    study_qc <- sample_qc[, .(
        samples = .N, pairs = data.table::uniqueN(patient), measured_genes = n_genes,
        min_library_size = min(library_size), max_library_size = max(library_size),
        min_detected_genes = min(genes_detected), max_detected_genes = max(genes_detected),
        min_size_factor = min(size_factor), max_size_factor = max(size_factor),
        pc1_variance_pct = pc1_variance_pct[1], pc2_variance_pct = pc2_variance_pct[1],
        input_sha256 = pilot$fingerprint
    ), by = gse]
    titles <- sprintf("%s  |  PC1 %.0f%%, PC2 %.0f%%", study_qc$gse,
                      study_qc$pc1_variance_pct, study_qc$pc2_variance_pct)
    plot_data <- data.frame(sample_qc, panel = factor(
        titles[match(sample_qc$gse, study_qc$gse)], levels = titles
    ))
    qc_plot <- ggplot2::ggplot(plot_data, ggplot2::aes(pc1, pc2, color = sample_type)) +
        ggplot2::geom_point(size = 2.8) +
        ggplot2::geom_text(ggplot2::aes(label = patient), vjust = -0.9, size = 2.7, show.legend = FALSE) +
        ggplot2::facet_wrap(~ panel, scales = "free") +
        ggplot2::scale_color_manual(
            values = c(adjacent_normal = "#087975", primary_tumor = "#B14832"),
            breaks = tissues, labels = c("Adjacent normal", "Primary tumor")
        ) +
        ggplot2::scale_y_continuous(expand = ggplot2::expansion(mult = c(0.1, 0.18))) +
        ggplot2::labs(
            title = "Sample QC for the four CRC pilot studies", x = "PC1", y = "PC2", color = NULL,
            subtitle = "Separate PCA per study on the 500 most variable variance-stabilized genes",
            caption = "Point labels identify patients within each study."
        ) +
        ggplot2::theme_bw(base_size = 11) +
        ggplot2::theme(legend.position = "top", plot.title = ggplot2::element_text(face = "bold"),
                       panel.grid.minor = ggplot2::element_blank())
    ggplot2::ggsave(output_path("qc_pca.png"), qc_plot, device = ragg::agg_png,
                    width = 10.4, height = 7.4, dpi = 170, bg = "white")
    write_csv(sample_qc, "sample_qc.csv")
    write_csv(study_qc, "study_qc.csv")
    print(as.data.frame(study_qc)[setdiff(names(study_qc), "input_sha256")])
    message("Verified 54 samples, 27 matched pairs and 39,376 shared measured genes. Review QC before fitting.")
}

fit_studies <- function(pilot) {
    qc <- data.table::fread(output_path("study_qc.csv"), data.table = FALSE)
    stopifnot(setequal(qc$gse, studies), nrow(qc) == 4L, all(qc$input_sha256 == pilot$fingerprint))
    stopifnot(identical(qc$pairs[match(studies, qc$gse)], unname(expected_pairs)))
    summary <- vector("list", length(studies))
    effects <- vector("list", length(studies))
    for (i in seq_along(studies)) {
        gse <- studies[i]
        message("Fitting ", gse, " with ", expected_pairs[[gse]], " matched patients")
        dds <- study_dataset(pilot, gse)
        fitted <- DESeq2::DESeq(dds, test = "Wald", fitType = "parametric", betaPrior = FALSE,
                                minReplicatesForReplace = Inf, quiet = TRUE)
        stopifnot(coefficient %in% DESeq2::resultsNames(fitted))
        effect <- DESeq2::results(fitted, name = coefficient, independentFiltering = FALSE)
        stopifnot(identical(rownames(effect), pilot$genes$gene_id))
        converged <- S4Vectors::mcols(fitted)$betaConv
        stopifnot(length(converged) == n_genes)
        valid_effect <- is.finite(effect$log2FoldChange) & is.finite(effect$lfcSE) & effect$lfcSE > 0
        valid_p <- is.finite(effect$pvalue) & effect$pvalue >= 0 & effect$pvalue <= 1
        status <- rep("tested", n_genes)
        status[!valid_p] <- "not_tested_by_deseq2"
        status[!valid_effect] <- "invalid_effect"
        status[is.na(converged) | !converged] <- "not_converged"
        status[rowSums(DESeq2::counts(fitted)) == 0] <- "all_zero"
        critical <- qnorm(0.975)
        effects[[i]] <- data.frame(
            pilot$genes, gse = gse, n_pairs = expected_pairs[[gse]], base_mean = effect$baseMean,
            log2_fold_change = effect$log2FoldChange, standard_error = effect$lfcSE,
            ci95_lower = ifelse(status == "tested", effect$log2FoldChange - critical * effect$lfcSE, NA_real_),
            ci95_upper = ifelse(status == "tested", effect$log2FoldChange + critical * effect$lfcSE, NA_real_),
            p_value = effect$pvalue, fdr_bh = effect$padj, status = status
        )
        epcam <- effect[epcam_id, "log2FoldChange"]
        reverse <- DESeq2::results(fitted, contrast = c("tissue", tissues),
                                   independentFiltering = FALSE)[epcam_id, "log2FoldChange"]
        stopifnot(is.finite(epcam), is.finite(reverse), abs(epcam + reverse) < 1e-10)
        summary[[i]] <- data.frame(
            gse = gse, n_pairs = expected_pairs[[gse]], design = "~ patient + tissue",
            reference = tissues[1], contrast = coefficient, tested_genes = sum(status == "tested"),
            dispersion_fit = attr(DESeq2::dispersionFunction(fitted), "fitType"),
            epcam_log2_fold_change = epcam, epcam_reversed_contrast = reverse,
            input_sha256 = pilot$fingerprint
        )
        message(gse, " completed with ", sum(status == "tested"), " usable study estimates")
    }
    write_csv(data.table::rbindlist(effects), "study_effects.csv.gz", compress = "gzip")
    write_csv(data.table::rbindlist(summary), "study_models.csv")
}

estimate_meta <- function(effect, se) {
    warnings <- character()
    attempt <- function(control) {
        tryCatch(withCallingHandlers(
            metafor::rma.uni(yi = effect, sei = se, method = "REML", test = "adhoc", control = control),
            warning = function(warning) {
                warnings <<- c(warnings, conditionMessage(warning))
                invokeRestart("muffleWarning")
            }
        ), error = identity)
    }
    fit <- attempt(list())
    if (inherits(fit, "error") && grepl("converg", conditionMessage(fit), ignore.case = TRUE)) {
        fit <- attempt(list(stepadj = 0.5, maxiter = 1000))
    }
    list(fit = fit, warnings = paste(unique(warnings), collapse = " | "))
}

epcam_forest <- function(study_rows, pooled_row) {
    stopifnot(
        all(study_rows$status == "tested"), all(study_rows$gene_id == epcam_id),
        pooled_row$status == "pooled", pooled_row$gene_id == epcam_id,
        pooled_row$n_studies == length(studies)
    )
    weights <- 1 / (study_rows$standard_error^2 + pooled_row$tau_squared)
    weighted_lfc <- sum(weights * study_rows$log2_fold_change) / sum(weights)
    dof <- nrow(study_rows) - 1L
    scale <- max(1, sum(weights * (study_rows$log2_fold_change - weighted_lfc)^2) / dof)
    modified_se <- sqrt(scale / sum(weights))
    interval <- weighted_lfc + c(-1, 1) * qt(0.975, df = dof) * modified_se
    stopifnot(
        abs(weighted_lfc - pooled_row$log2_fold_change) < 1e-10,
        abs(modified_se - pooled_row$standard_error) < 1e-10,
        all(abs(interval - c(pooled_row$ci95_lower, pooled_row$ci95_upper)) < 1e-10)
    )

    label <- c(sprintf("%s  (%d pairs)", study_rows$gse, study_rows$n_pairs),
               sprintf("Pooled  (%d studies)", pooled_row$n_studies))
    points <- data.frame(
        label = factor(label, levels = rev(label)),
        effect = c(study_rows$log2_fold_change, pooled_row$log2_fold_change),
        lower = c(study_rows$ci95_lower, pooled_row$ci95_lower),
        upper = c(study_rows$ci95_upper, pooled_row$ci95_upper),
        type = c(rep("Study", nrow(study_rows)), "Pooled")
    )
    forest <- ggplot2::ggplot(points, ggplot2::aes(effect, label, color = type)) +
        ggplot2::geom_vline(xintercept = 0, color = "#8193A1", linewidth = 0.55, linetype = "dashed") +
        ggplot2::geom_segment(ggplot2::aes(x = lower, xend = upper, yend = label), linewidth = 0.9) +
        ggplot2::geom_point(ggplot2::aes(shape = type), size = 3.7) +
        ggplot2::scale_color_manual(values = c(Study = "#087975", Pooled = "#1B2A3B")) +
        ggplot2::scale_shape_manual(values = c(Study = 16, Pooled = 18)) +
        ggplot2::labs(
            title = "EPCAM expression in primary colorectal tumors",
            subtitle = "Study estimates and random-effects pooled estimate with 95% confidence intervals",
            x = "log2 fold change (primary tumor / adjacent normal)", y = NULL,
            caption = "Study intervals use DESeq2 standard errors. The pooled interval uses modified Knapp-Hartung."
        ) +
        ggplot2::theme_minimal(base_size = 12) +
        ggplot2::theme(
            legend.position = "none", panel.grid.minor = ggplot2::element_blank(),
            panel.grid.major.y = ggplot2::element_blank(), axis.text.y = ggplot2::element_text(color = "#1B2A3B"),
            plot.title = ggplot2::element_text(face = "bold", color = "#1B2A3B", size = 17),
            plot.title.position = "plot", plot.caption.position = "plot",
            plot.caption = ggplot2::element_text(hjust = 0, color = "#445668"),
            plot.margin = ggplot2::margin(18, 22, 15, 15)
        )
    built <- ggplot2::ggplot_build(forest)$data
    stopifnot(
        isTRUE(all.equal(built[[2]]$x, points$lower)), isTRUE(all.equal(built[[2]]$xend, points$upper)),
        isTRUE(all.equal(built[[3]]$x, points$effect))
    )
    ggplot2::ggsave(output_path("epcam_forest.png"), forest, device = ragg::agg_png,
                    width = 9.7, height = 4.8, dpi = 180, bg = "white")
    message(sprintf("EPCAM pooled log2 fold change %.4f, 95%% CI [%.4f, %.4f], p %.5g",
                    weighted_lfc, interval[1], interval[2], pooled_row$p_value))
}

pool_studies <- function() {
    model <- data.table::fread(output_path("study_models.csv"), data.table = FALSE)
    qc <- data.table::fread(output_path("study_qc.csv"), data.table = FALSE)
    stopifnot(
        nrow(model) == 4L, setequal(model$gse, studies), all(model$design == "~ patient + tissue"),
        all(model$contrast == coefficient), all(model$reference == tissues[1]),
        length(unique(qc$input_sha256)) == 1L, all(model$input_sha256 == qc$input_sha256[1]),
        all(model$n_pairs[match(studies, model$gse)] == expected_pairs)
    )
    effects <- read.csv(output_path("study_effects.csv.gz"), stringsAsFactors = FALSE)
    by_study <- lapply(studies, function(gse) effects[effects$gse == gse, ])
    genes <- by_study[[1]][c("gene_id", "gene_symbol")]
    stopifnot(
        nrow(effects) == n_genes * length(studies), nrow(genes) == n_genes,
        !anyDuplicated(genes$gene_id), all(vapply(by_study, function(table) {
            identical(table$gene_id, genes$gene_id) && identical(table$gene_symbol, genes$gene_symbol)
        }, logical(1)))
    )
    extract <- function(field) vapply(by_study, function(table) table[[field]], numeric(n_genes))
    lfc <- extract("log2_fold_change")
    se <- extract("standard_error")
    usable <- vapply(by_study, function(table) table$status == "tested", logical(n_genes))
    stopifnot(all(is.finite(lfc[usable])), all(is.finite(se[usable]) & se[usable] > 0))
    k <- rowSums(usable)
    candidates <- which(k >= 2)
    meta_columns <- c("log2_fold_change", "standard_error", "ci95_lower", "ci95_upper",
                      "p_value", "tau_squared", "i_squared_pct", "heterogeneity_p_value")
    estimates <- matrix(NA_real_, nrow = n_genes, ncol = length(meta_columns),
                        dimnames = list(NULL, meta_columns))
    status <- rep("insufficient_studies", n_genes)
    reason <- ifelse(k < 2, "Fewer than two usable study estimates", "")
    message("Pooling ", length(candidates), " genes with at least two usable effects")
    for (number in seq_along(candidates)) {
        i <- candidates[number]
        selected <- usable[i, ]
        meta <- estimate_meta(lfc[i, selected], se[i, selected])
        fit <- meta$fit
        if (inherits(fit, "error")) {
            status[i] <- "meta_fit_failed"
            reason[i] <- conditionMessage(fit)
        } else {
            values <- c(fit$b, fit$se, fit$ci.lb, fit$ci.ub, fit$pval, fit$tau2, fit$I2, fit$QEp)
            if (!all(is.finite(values)) || fit$se <= 0 || fit$k != k[i]) {
                status[i] <- "meta_fit_failed"
                reason[i] <- "Meta-analysis returned an invalid estimate or study count"
            } else {
                status[i] <- "pooled"
                reason[i] <- meta$warnings
                estimates[i, ] <- values
            }
        }
        if (number %% 2500L == 0L) message("Processed ", number, " of ", length(candidates), " genes")
    }
    pooled <- data.frame(
        genes, n_studies = as.integer(k), n_pairs = as.integer(usable %*% unname(expected_pairs)),
        contributing_gse = vapply(seq_len(n_genes), function(i) paste(studies[usable[i, ]], collapse = "|"), ""),
        estimates, fdr_bh = NA_real_, status = status, notes = reason
    )
    tested <- status == "pooled"
    pooled$fdr_bh[tested] <- p.adjust(pooled$p_value[tested], method = "BH")
    stopifnot(any(tested), all(is.finite(pooled$fdr_bh[tested])))
    epcam_study <- data.table::rbindlist(lapply(by_study, function(table) table[table$gene_id == epcam_id, ]))
    epcam_forest(epcam_study, pooled[pooled$gene_id == epcam_id, ])
    write_csv(pooled, "gene_meta_analysis.csv")
    packages <- c("DESeq2", "rhdf5", "metafor", "metadat", "mathjaxr", "data.table", "ggplot2", "ragg")
    versions <- vapply(packages, function(package) {
        read.dcf(file.path(find.package(package), "DESCRIPTION"), fields = "Version")[[1]]
    }, "")
    write_csv(data.frame(software = c("R", packages), version = c(as.character(getRversion()), versions)),
              "software_versions.csv")
    print(table(pooled$status))
    message("Pooled FDR < 0.05 for ", sum(pooled$fdr_bh < 0.05, na.rm = TRUE), " genes")
}

if (phase == "qc") {
    run_qc(read_pilot())
} else if (phase == "fit") {
    fit_studies(read_pilot())
} else {
    pool_studies()
}
