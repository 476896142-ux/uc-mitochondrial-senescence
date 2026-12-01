# Input preparation retained from the original analysis; plot and file-writing blocks omitted.
cohorts <- c("GSE75214", "GSE87466", "GSE38713")
counts <- do.call(rbind, lapply(cohorts, function(g) {
  ph <- load_pheno(g)
  data.frame(cohort = g, group = ph$group)
}))
counts_sum <- counts %>% count(cohort, group)
counts_sum$cohort <- factor(counts_sum$cohort, levels = cohorts)
dens <- do.call(rbind, lapply(cohorts, function(g) {
  e <- load_expr(g)
  set.seed(1)
  idx <- sample(seq_len(nrow(e)), min(3000, nrow(e)))
  data.frame(cohort = g, value = as.vector(e[idx, , drop = FALSE]))
}))
dens$cohort <- factor(dens$cohort, levels = cohorts)
pca_df <- do.call(rbind, lapply(cohorts, function(g) {
  e <- load_expr(g); ph <- load_pheno(g)
  ph <- ph[match(colnames(e), ph$sample_id), ]
  v <- apply(e, 1, var)
  top <- names(sort(v, decreasing = TRUE))[1:min(2000, length(v))]
  pc <- prcomp(t(e[top, , drop = FALSE]), scale. = FALSE)
  pv <- 100 * pc$sdev^2 / sum(pc$sdev^2)
  data.frame(cohort = g, PC1 = pc$x[, 1], PC2 = pc$x[, 2], group = ph$group,
             lab1 = sprintf("PC1 (%.1f%%)", pv[1]), lab2 = sprintf("PC2 (%.1f%%)", pv[2]))
}))
pca_df$cohort <- factor(pca_df$cohort, levels = cohorts)
