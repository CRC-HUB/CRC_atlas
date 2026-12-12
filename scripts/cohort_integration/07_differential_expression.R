# Paired limma-voom within studies followed by random-effects meta-analysis.
source("scripts/cohort_integration/common.R")
x <- raw_matrix()
qc <- read.csv(results("sample_qc.csv"))
coverage <- read.csv(out("hash_coverage.csv"))
stopifnot(identical(qc$gsm, meta$gsm), identical(coverage$gsm, meta$gsm))
review <- qc$review | !as.logical(coverage$complete_hashes)
pairs <- table(meta$patient_id[meta$paired], meta$pilot_condition[meta$paired])
stopifnot(ncol(pairs) == 2, all(pairs == 1))
gse <- unique(meta$gse)
stopifnot(length(gse) >= 3L)

fit_one <- function(idx) {
    sub <- droplevels(meta[idx, ])
    patient <- factor(sub$patient_id)
    arm <- factor(sub$pilot_condition, levels = c("Normal", "Tumor"))
    design <- model.matrix(~ patient + arm)
    stopifnot(nlevels(patient) >= 3L, all(table(patient, arm) == 1), qr(design)$rank == ncol(design))
    y <- x[, idx, drop = FALSE]
    # Require >=10 counts in at least half as many samples as pairs, minimum 3.
    keep <- rowSums(y >= cfg$min_count) >= max(3, ceiling(nlevels(patient)/2))
    y <- y[keep, , drop = FALSE]
    sf <- DESeq2::estimateSizeFactorsForMatrix(y, type = "poscounts")
    effective <- sf * exp(mean(log(colSums(y))))
    v <- limma::voom(y, design, lib.size = effective, normalize.method = "none", plot = FALSE)
    fit <- limma::eBayes(limma::lmFit(v, design))
    data.frame(gene_id = rownames(y), gse = sub$gse[1], pairs = nlevels(patient),
               log2FC = fit$coefficients[, "armTumor"],
               se = fit$stdev.unscaled[, "armTumor"] * sqrt(fit$s2.post),
               p = fit$p.value[, "armTumor"], fdr = p.adjust(fit$p.value[, "armTumor"], "BH"))
}

# DerSimonian-Laird variance, modified Hartung-Knapp t interval (scale >= 1).
pool <- function(b, se, min_k) {
    ok <- is.finite(b) & is.finite(se) & se > 0
    k <- rowSums(ok)
    b[!ok] <- 0
    w <- 1 / se^2
    w[!ok] <- 0
    sw <- rowSums(w)
    fixed <- rowSums(w*b) / sw
    Q <- rowSums(w * (b - fixed)^2)
    tau2 <- pmax(0, (Q - k + 1) / (sw - rowSums(w^2) / sw))
    rw <- 1 / (se^2 + tau2)
    rw[!ok] <- 0
    effect <- rowSums(rw*b) / rowSums(rw)
    scale <- pmax(1, rowSums(rw*(b-effect)^2) / pmax(1,k-1))
    err <- sqrt(scale / rowSums(rw))
    crit <- qt(.975, pmax(k-1,1))
    p <- 2 * pt(-abs(effect/err), pmax(k-1,1))
    valid <- k >= min_k & is.finite(p)
    p[!valid] <- NA_real_
    effect[!valid] <- NA_real_
    data.frame(gene_id=rownames(b), studies=k, log2FC=effect, lower95=effect-crit*err,
               upper95=effect+crit*err, tau2=tau2, I2_pct=100*pmax(0, Q-k+1)/pmax(Q,1e-20),
               concordant=rowSums(ok & sign(b)==sign(effect)), p=p, fdr=p.adjust(p,"BH"))
}

run_analysis <- function(include, suffix) {
    indices <- lapply(gse, function(g) which(meta$gse == g & include))
    fits <- lapply(indices, fit_one)
    tab <- do.call(rbind, fits)
    export(tab, paste0("study_effects",suffix,".csv"))
    b <- se <- matrix(NA_real_, nrow(x), length(gse), dimnames=list(rownames(x),gse))
    for (i in seq_along(fits)) {
        z <- fits[[i]]
        b[z$gene_id,i] <- z$log2FC
        se[z$gene_id,i] <- z$se
    }
    min_k <- max(3L, ceiling(length(gse)/2))
    res <- pool(b, se, min_k)
    # Omit one study at a time and count sign stability only for evaluable re-fits.
    loo <- sapply(seq_along(gse), function(j) pool(b[,-j],se[,-j],min_k)$log2FC)
    loo[!is.finite(b)] <- NA_real_
    res$loo_evaluable <- rowSums(is.finite(loo))
    res$loo_same_sign <- rowSums(sign(loo)==sign(res$log2FC), na.rm=TRUE)
    res <- res[is.finite(res$p), ]
    res <- res[order(res$fdr, res$p), ]
    export(res, paste0("meta_analysis",suffix,".csv"))
    cat(suffix, sum(include)/2, "pairs,", nrow(res), "tested genes,",
        sum(res$fdr < cfg$fdr), "below FDR",cfg$fdr,"\n")
    res
}
main <- run_analysis(meta$paired, "")
sensitivity <- run_analysis(meta$paired & !meta$patient_id %in% meta$patient_id[review], "_sensitivity")
joint <- merge(main[,c("gene_id","log2FC","fdr")],sensitivity[,c("gene_id","log2FC","fdr")],
               by="gene_id",all.x=TRUE,suffixes=c("_primary","_sensitivity"))
export(joint, "sensitivity_comparison.csv")
writeLines(c(capture.output(sessionInfo()), paste("limma",getNamespaceVersion("limma")),
             paste("DESeq2",getNamespaceVersion("DESeq2"))), results("session_info.txt"))
