source("scripts/cohort_integration/common.R")
x <- log2(readRDS(out("normalized_counts.rds")) + 1)
stopifnot(identical(colnames(x), meta$gsm))
# Top variable genes chosen once. Removal of study effects is for display only.
idx <- head(order(apply(x, 1, var), decreasing = TRUE), 1000)
x <- x[idx, ]
arm <- factor(meta$pilot_condition, levels = c("Normal", "Tumor"))
study <- factor(meta$gse)
design <- model.matrix(~arm)
stopifnot(qr(model.matrix(~study + arm))$rank == nlevels(study)+1)
adjusted <- limma::removeBatchEffect(x, batch = study, design = design)
pal <- hcl.colors(nlevels(study), "Dark 3")
pdf(results("study_pca.pdf"), width = 13, height = 7)
par(mfrow = c(1,2), mar = c(5,5,4,1))
pca <- function(mat, name) {
    gram <- crossprod(mat-rowMeans(mat))
    eig <- eigen(gram, symmetric = TRUE)
    pct <- 100 * eig$values / sum(eig$values)
    scores <- sweep(eig$vectors[,1:10], 2, sqrt(pmax(eig$values[1:10], 0)), "*")
    colnames(scores) <- paste0("PC", 1:10)
    export(data.frame(meta[,c("gsm","gse","pilot_condition")], scores), paste0("pca_", name, ".csv"))
    plot(scores[,1], scores[,2], col = pal[study], pch = c(1,16)[arm], cex = .85,
         xlab = sprintf("PC1 (%.1f%%)",pct[1]), ylab = sprintf("PC2 (%.1f%%)",pct[2]),
         main = if(name == "original") "Before adjustment" else "Study-adjusted view")
    legend("topleft", legend = levels(arm), pch = c(1,16), bty = "n", cex = .82)
    legend("bottomright", legend = levels(study), col = pal, pch = 15, ncol = 2, cex = .70, bg = "white")
    data.frame(view = name, pc = 1:10, variance_pct = pct[1:10],
               study_R2 = apply(scores, 2, function(z) summary(lm(z ~ study))$r.squared),
               condition_R2 = apply(scores, 2, function(z) summary(lm(z ~ arm))$r.squared))
}
stats <- rbind(pca(x, "original"), pca(adjusted, "adjusted"))
invisible(dev.off())
export(stats, "pca_variance.csv")
print(stats[1:2, ])
