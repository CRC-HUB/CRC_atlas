#!/usr/bin/env Rscript

suppressPackageStartupMessages(library(rhdf5))

read_index <- function(directory, filename) {
    read.delim(file.path(directory, filename), colClasses = "character",
               check.names = FALSE, na.strings = NULL, fileEncoding = "UTF-8")
}

read_count_block <- function(path, rows, columns, skip_columns = 0L) {
    source <- file(path, open = "rb")
    on.exit(close(source))
    if (skip_columns > 0) {
        seek(source, as.double(skip_columns) * rows * 8, origin = "start")
    }
    values <- readBin(source, "double", n = rows * columns, size = 8, endian = "little")
    stopifnot(length(values) == rows * columns)
    matrix(values, nrow = rows, ncol = columns)
}

write_vector <- function(path, dataset, values) {
    strings <- enc2utf8(as.character(values))
    size <- max(1L, nchar(strings, type = "bytes"))
    stopifnot(h5createDataset(path, dataset, dims = length(strings), storage.mode = "character",
                             size = size, encoding = "UTF-8", chunk = min(length(strings), 4096L),
                             level = 4, native = TRUE))
    h5write(strings, path, dataset, native = TRUE)
}

write_columns <- function(path, group, table) {
    stopifnot(h5createGroup(path, group))
    for (name in names(table)) {
        write_vector(path, paste(group, name, sep = "/"), table[[name]])
    }
}

write_matrix_dataset <- function(path, dataset, rows, columns, chunk_columns) {
    # rhdf5 creates datasets from R-order dimensions. The native reader and
    # writer then address the resulting physical gene-by-GSM layout.
    stopifnot(h5createDataset(path, dataset, dims = c(columns, rows),
                             chunk = c(min(chunk_columns, columns), min(2048L, rows)),
                             storage.mode = "double", H5type = "H5T_IEEE_F64LE",
                             fillValue = NaN, level = 4, native = TRUE))
}

set_attributes <- function(path, studies) {
    file <- H5Fopen(path, native = TRUE)
    on.exit(H5Fclose(file))
    dataset <- H5Dopen(file, "counts")
    on.exit(H5Dclose(dataset), add = TRUE, after = FALSE)
    h5writeAttribute("geo-gene-counts-v1", file, "schema_version")
    h5writeAttribute(as.integer(studies), file, "study_count")
    h5writeAttribute(c("genes", "gsm"), dataset, "axis_order")
    h5writeAttribute("NaN denotes missing gene-level measurements", dataset, "missing_values")
}

write_source_features <- function(path, blocks, gsm) {
    has_features <- which(blocks$n_features > 0L)
    if (length(has_features) == 0L) {
        return(invisible(NULL))
    }
    stopifnot(h5createGroup(path, "source_features"))
    for (i in has_features) {
        group <- paste0("source_features/", blocks$gse[i])
        features <- readLines(blocks$features_path[i], encoding = "UTF-8")
        positions <- seq.int(blocks$first[i], blocks$last[i])
        stopifnot(length(features) == blocks$n_features[i], !anyDuplicated(features),
                  file.size(blocks$feature_counts_path[i]) == length(features) * length(positions) * 8)
        raw <- read_count_block(blocks$feature_counts_path[i], length(features), length(positions))
        stopifnot(h5createGroup(path, group))
        write_vector(path, paste0(group, "/features"), features)
        write_vector(path, paste0(group, "/gsm"), gsm[positions])
        dataset <- paste0(group, "/counts")
        write_matrix_dataset(path, dataset, nrow(raw), ncol(raw), 32L)
        h5write(raw, path, dataset, native = TRUE)
        check <- h5read(path, dataset, native = TRUE)
        stopifnot(identical(as.vector(raw), as.vector(check)))
    }
}

write_alternate_counts <- function(path, alternatives, gsm) {
    if (nrow(alternatives) == 0L) {
        return(invisible(NULL))
    }
    stopifnot(h5createGroup(path, "alternate_counts"))
    for (i in seq_len(nrow(alternatives))) {
        source <- alternatives[i, ]
        group <- paste0("alternate_counts/", source$gse)
        labels <- strsplit(source$gsm, " ", fixed = TRUE)[[1]]
        genes <- readLines(source$gene_path, encoding = "UTF-8")
        stopifnot(length(labels) == as.integer(source$n_samples), !anyDuplicated(labels),
                  all(labels %in% gsm), length(genes) == as.integer(source$n_genes),
                  !anyDuplicated(genes))
        counts <- read_count_block(source$counts_path, length(genes), length(labels))
        stopifnot(h5createGroup(path, group))
        write_vector(path, paste0(group, "/genes"), genes)
        write_vector(path, paste0(group, "/gsm"), labels)
        write_vector(path, paste0(group, "/count_type"), source$count_type)
        write_vector(path, paste0(group, "/source_url"), source$source_url)
        dataset <- paste0(group, "/counts")
        write_matrix_dataset(path, dataset, nrow(counts), ncol(counts), 32L)
        h5write(counts, path, dataset, native = TRUE)
        stopifnot(identical(counts, h5read(path, dataset, native = TRUE)))
    }
}

write_h5 <- function(directory, destination) {
    genes <- read_index(directory, "genes.tsv")
    samples <- read_index(directory, "samples.tsv")
    studies <- read_index(directory, "studies.tsv")
    blocks <- read_index(directory, "blocks.tsv")
    alternatives <- read_index(directory, "alternate_counts.tsv")
    for (field in c("n_genes", "n_samples", "n_features")) {
        blocks[[field]] <- as.integer(blocks[[field]])
    }
    blocks$last <- cumsum(blocks$n_samples)
    blocks$first <- blocks$last - blocks$n_samples + 1L
    sample_gse <- rep(blocks$gse, blocks$n_samples)
    stopifnot(nrow(genes) > 0L, nrow(samples) > 0L, nrow(studies) > 0L,
              !anyDuplicated(genes$gene), !anyDuplicated(samples$gsm),
              all(grepl("^GSM[0-9]+$", samples$gsm)), !anyDuplicated(studies$gse),
              identical(sample_gse, samples$gse), identical(blocks$gse, studies$gse),
              identical(blocks$n_samples, as.integer(studies$matrix_samples)))

    mapping <- setNames(lapply(unique(blocks$gene_path), function(path) {
        positions <- match(readLines(path, encoding = "UTF-8"), genes$gene)
        stopifnot(!anyNA(positions), !anyDuplicated(positions))
        positions
    }), unique(blocks$gene_path))

    partial <- paste0(destination, ".part")
    if (file.exists(destination) || file.exists(partial)) {
        stop("Destination or staging file already exists")
    }
    stopifnot(h5createFile(partial))
    on.exit(H5close(), add = TRUE)
    chunk_columns <- 32L
    write_matrix_dataset(partial, "counts", nrow(genes), nrow(samples), chunk_columns)
    write_vector(partial, "genes", genes$gene)
    write_vector(partial, "gsm", samples$gsm)
    write_columns(partial, "gene_metadata", genes[names(genes) != "gene"])
    write_columns(partial, "sample_metadata", samples[names(samples) != "gsm"])
    write_columns(partial, "study_coverage", studies)
    set_attributes(partial, nrow(studies))

    for (first in seq.int(1L, nrow(samples), by = chunk_columns)) {
        last <- min(first + chunk_columns - 1L, nrow(samples))
        slab <- matrix(NaN, nrow = nrow(genes), ncol = last - first + 1L)
        for (i in which(blocks$last >= first & blocks$first <= last)) {
            start <- max(first, blocks$first[i])
            end <- min(last, blocks$last[i])
            rows <- mapping[[blocks$gene_path[i]]]
            stopifnot(length(rows) == blocks$n_genes[i])
            values <- read_count_block(blocks$counts_path[i], length(rows), end - start + 1L,
                                       start - blocks$first[i])
            stopifnot(all(colSums(is.finite(values)) > 0L))
            slab[rows, seq.int(start, end) - first + 1L] <- values
        }
        region <- list(start = c(1L, first), count = dim(slab))
        h5write(slab, partial, "counts", start = region$start, count = region$count, native = TRUE)
        observed <- h5read(partial, "counts", start = region$start, count = region$count, native = TRUE)
        stopifnot(identical(as.vector(slab), as.vector(observed)))
        if ((first - 1L) %% (chunk_columns * 16L) == 0L || last == nrow(samples)) {
            cat(sprintf("Wrote and verified %d/%d GSM columns.\n", last, nrow(samples)))
            flush.console()
        }
    }

    write_source_features(partial, blocks, samples$gsm)
    write_alternate_counts(partial, alternatives, samples$gsm)
    contents <- h5ls(partial, recursive = FALSE, native = TRUE)
    dims <- as.integer(strsplit(contents$dim[contents$name == "counts"], " x ", fixed = TRUE)[[1]])
    stopifnot(identical(dims, c(nrow(genes), nrow(samples))),
              identical(as.vector(h5read(partial, "genes", native = TRUE)), genes$gene),
              identical(as.vector(h5read(partial, "gsm", native = TRUE)), samples$gsm),
              identical(as.vector(h5read(partial, "study_coverage/gse", native = TRUE)), studies$gse),
              identical(as.vector(h5read(partial, "sample_metadata/gse", native = TRUE)), samples$gse))
    H5close()
    stopifnot(file.rename(partial, destination))
    cat(sprintf("Verified HDF5 with %d genes, %d unique GSM columns and %d studies.\n",
                nrow(genes), nrow(samples), nrow(studies)))
}

arguments <- commandArgs(trailingOnly = TRUE)
if (length(arguments) != 2L) {
    stop("Usage: Rscript write_geo_counts_h5.R BUILD_INDEX_DIR OUTPUT.h5")
}
write_h5(arguments[1], arguments[2])
