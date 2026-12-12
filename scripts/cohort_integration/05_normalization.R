source("scripts/cohort_integration/common.R")
x <- raw_matrix()
qc <- read.csv(results("gene_qc.csv"), colClasses = c(gene_id = "character"))
stopifnot(identical(qc$gene_id, rownames(x)))
x <- x[qc$keep, , drop = FALSE]
# Global size factors are for exploration. DE uses fresh factors within each GSE.
sf <- DESeq2::estimateSizeFactorsForMatrix(x, type = "poscounts")
stopifnot(all(is.finite(sf) & sf > 0))
normalized <- sweep(x, 2, sf, "/")
export(data.frame(gsm = meta$gsm, size_factor = sf), "size_factors.csv")
saveRDS(normalized, out("normalized_counts.rds"), compress = FALSE)
cat("Saved normalized counts for", ncol(normalized), "samples.\n")
