#!/usr/bin/env Rscript

# Create a catalog-filtered copy of a GEO HDF5 without recalculating any counts.
# Usage: Rscript filter_geo_counts_h5.R INPUT.h5 KEEP_GSE.txt OUTPUT.h5
suppressPackageStartupMessages(library(rhdf5))

filter_h5 <- function(input, accessions, output) {
    stopifnot(file.exists(input), !file.exists(output))
    keep <- unique(trimws(readLines(accessions, encoding = "UTF-8")))
    stopifnot(length(keep) > 0L, all(grepl("^GSE[0-9]+$", keep)))
    source <- H5Fopen(input, flags = "H5F_ACC_RDONLY", native = TRUE)
    on.exit(H5close(), add = TRUE)
    read <- function(name) h5read(source, name, native = TRUE)
    original_gse <- as.vector(read("sample_metadata/gse"))
    original_gsm <- as.vector(read("gsm"))
    original_studies <- as.vector(read("study_coverage/gse"))
    sample_index <- which(original_gse %in% keep)
    study_index <- which(original_studies %in% keep)
    selected_gse <- original_gse[sample_index]
    selected_gsm <- original_gsm[sample_index]
    selected_studies <- original_studies[study_index]
    stopifnot(length(sample_index) > 0L, !anyDuplicated(original_gsm),
              !anyDuplicated(original_studies), setequal(selected_gse, selected_studies))
    genes <- as.vector(read("genes"))
    n_genes <- length(genes)
    n_samples <- length(sample_index)
    contents <- h5ls(source, recursive = 2, native = TRUE)
    original_shape <- paste(n_genes, length(original_gsm), sep = " x ")
    stopifnot(identical(contents$dim[contents$group == "/" & contents$name == "counts"], original_shape))
    cat(sprintf("Retaining %d/%d studies and %d/%d GSM columns.\n",
                length(selected_studies), length(original_studies), n_samples, length(original_gsm)))
    stopifnot(h5createFile(output))
    target <- H5Fopen(output, native = TRUE)
    # Preserve complete gene metadata, plus any retained study-specific data groups.
    H5Ocopy(source, "genes", target, "genes")
    H5Ocopy(source, "gene_metadata", target, "gene_metadata")
    for (group in c("source_features", "alternate_counts")) {
        has_group <- any(contents$group == "/" & contents$name == group)
        if (!has_group) next
        children <- contents$name[contents$group == paste0("/", group) & contents$otype == "H5I_GROUP"]
        retained <- children[children %in% selected_studies]
        if (!length(retained)) next
        stopifnot(h5createGroup(target, group))
        for (gse in retained) {
            name <- paste(group, gse, sep = "/")
            H5Ocopy(source, name, target, name)
            original_labels <- as.vector(read(paste0(name, "/gsm")))
            stopifnot(all(original_labels %in% selected_gsm),
                      identical(original_labels, as.vector(h5read(target, paste0(name, "/gsm"), native = TRUE))))
        }
    }

    write_vector <- function(name, values) {
        values <- as.vector(values)
        size <- max(1L, nchar(enc2utf8(values), type = "bytes"))
        stopifnot(h5createDataset(target, name, dims = length(values), storage.mode = "character",
                                 size = size, encoding = "UTF-8", chunk = min(length(values), 4096L),
                                 level = 4, native = TRUE))
        h5write(enc2utf8(values), target, name, native = TRUE)
        stopifnot(identical(values, as.vector(h5read(target, name, native = TRUE))))
    }
    write_vector("gsm", selected_gsm)
    for (group in c("sample_metadata", "study_coverage")) {
        stopifnot(h5createGroup(target, group))
        fields <- contents$name[contents$group == paste0("/", group) & contents$otype == "H5I_DATASET"]
        index <- if (group == "sample_metadata") sample_index else study_index
        for (field in fields) {
            name <- paste(group, field, sep = "/")
            write_vector(name, as.vector(read(name))[index])
        }
    }

    # Match the original matrix's physical gene-by-GSM shape, precision and chunking.
    chunk_columns <- 32L
    stopifnot(h5createDataset(target, "counts", dims = c(n_samples, n_genes),
                             chunk = c(min(chunk_columns, n_samples), min(2048L, n_genes)),
                             storage.mode = "double", H5type = "H5T_IEEE_F64LE",
                             fillValue = NaN, level = 4, native = TRUE))
    attrs <- h5readAttributes(source, "/")
    attrs$study_count <- as.integer(length(selected_studies))
    for (name in names(attrs)) h5writeAttribute(attrs[[name]], target, name)
    old_attributes <- h5readAttributes(source, "counts")
    dataset <- H5Dopen(target, "counts")
    for (name in setdiff(names(old_attributes), "rhdf5-NA.OK")) {
        h5writeAttribute(old_attributes[[name]], dataset, name)
    }
    H5Dclose(dataset)
    # Read retained counts directly from the original, write to contiguous columns,
    # and read back each slab to prove every retained value is unchanged.
    for (first in seq.int(1L, n_samples, by = chunk_columns)) {
        last <- min(first + chunk_columns - 1L, n_samples)
        columns <- sample_index[seq.int(first, last)]
        if (all(diff(columns) == 1L)) {
            slab <- h5read(source, "counts", start = c(1L, columns[1]),
                           count = c(n_genes, length(columns)), native = TRUE)
        } else {
            slab <- h5read(source, "counts", index = list(NULL, columns), native = TRUE)
        }
        stopifnot(identical(dim(slab), c(n_genes, length(columns))))
        h5write(slab, target, "counts", start = c(1L, first), count = dim(slab), native = TRUE)
        observed <- h5read(target, "counts", start = c(1L, first), count = dim(slab), native = TRUE)
        stopifnot(identical(as.vector(slab), as.vector(observed)))
        if ((first - 1L) %% (chunk_columns * 16L) == 0L || last == n_samples) {
            cat(sprintf("Copied and verified %d/%d GSM columns.\n", last, n_samples))
            flush.console()
        }
    }
    stopifnot(identical(as.vector(h5read(target, "genes", native = TRUE)), genes),
              identical(as.vector(h5read(target, "gsm", native = TRUE)), selected_gsm),
              identical(as.vector(h5read(target, "sample_metadata/gse", native = TRUE)), selected_gse),
              identical(as.vector(h5read(target, "study_coverage/gse", native = TRUE)), selected_studies),
              identical(as.integer(h5readAttributes(target, "/")$study_count), as.integer(length(selected_studies))))
    final <- h5ls(target, recursive = 2, native = TRUE)
    stopifnot(identical(final$dim[final$group == "/" & final$name == "counts"],
                        paste(n_genes, n_samples, sep = " x ")),
              !any(final$name[final$group %in% c("/source_features", "/alternate_counts")] %in%
                   setdiff(original_studies, selected_studies)))
    H5Fclose(target)
    H5Fclose(source)
    cat(sprintf("Verified: %d genes, %d GSM columns, %d studies.\n", n_genes, n_samples, length(selected_studies)))
}

arguments <- commandArgs(trailingOnly = TRUE)
if (length(arguments) != 3L) stop("Usage: Rscript filter_geo_counts_h5.R INPUT.h5 KEEP_GSE.txt OUTPUT.h5")
filter_h5(arguments[1], arguments[2], arguments[3])
