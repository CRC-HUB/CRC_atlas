source("scripts/cohort_integration/common.R")
x <- raw_matrix()
depth <- colSums(x)
detected <- colSums(x > 0)
stopifnot(all(depth > 0), cfg$min_count > 0, cfg$min_samples > 0)
# Flag conspicuous low-complexity or low-depth libraries within the same study.
low <- function(v) {
    z <- log2(v + 1)
    z < median(z) - max(3 * mad(z), 1)
}
qc <- data.frame(meta[,c("gsm","gse","pilot_condition","paired")], total_counts = depth,
                 detected_genes = detected, top_gene_fraction = apply(x, 2, max) / depth,
                 low_depth = as.logical(ave(depth, meta$gse, FUN = low)),
                 low_complexity = as.logical(ave(detected, meta$gse, FUN = low)))
qc$review <- qc$low_depth | qc$low_complexity
export(qc, "sample_qc.csv")
n <- rowSums(x >= cfg$min_count)
keep <- n >= cfg$min_samples
stopifnot(sum(keep) > 1)
export(data.frame(gene_id = rownames(x), samples_passing = n, keep = keep), "gene_qc.csv")
pdf(results("sample_qc.pdf"), width = 11, height = 7)
par(mfrow = c(2,1), mar = c(4.5,5,2,1), las = 2, cex.axis = .78)
boxplot(log10(total_counts) ~ gse, qc, col = "#BFDCD3", xlab = "", ylab = "Log10 total counts")
boxplot(detected_genes ~ gse, qc, col = "#BFD3EA", xlab = "", ylab = "Genes detected")
invisible(dev.off())
cat(sum(keep), "genes retained,", sum(qc$review), "samples flagged for review. No automatic removal.\n")
