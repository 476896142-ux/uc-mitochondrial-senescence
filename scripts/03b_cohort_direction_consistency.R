# Run from the public repository root; set PROJECT_ROOT to your local analysis directory.
source("scripts/_config.R")

# Recompute strict consensus using cohort-level direction consistency
# (fraction of discovery cohorts whose logFC sign matches the meta direction).
stab <- read.csv(file.path(PROJECT_ROOT, "05_results/03_stability/stability_results.csv"), stringsAsFactors = FALSE)
cohorts <- c("GSE75214","GSE87466","GSE38713")
lim <- lapply(cohorts, function(g) {
  d <- read.csv(file.path(file.path(PROJECT_ROOT, "05_results/01_meta"), paste0(g, "_limma_deg.csv")), stringsAsFactors = FALSE)
  d$gene <- toupper(d$gene); d
})
names(lim) <- cohorts

cohort_dir <- sapply(stab$gene, function(g) {
  s <- sapply(cohorts, function(k) {
    v <- lim[[k]]$logFC[lim[[k]]$gene == g]
    if (length(v) == 0) NA else sign(v[1])
  })
  mean(s == sign(stab$meta_logFC[stab$gene == g]), na.rm = TRUE)
})
stab$direction_cohort <- cohort_dir
stab <- stab[order(-stab$consensus_freq, -stab$direction_cohort), ]
write.csv(stab, file.path(PROJECT_ROOT, "05_results/03_stability/stability_results_with_cohort_direction.csv"), row.names = FALSE)

strict <- stab[stab$consensus_freq >= 0.80 & stab$direction_cohort >= 0.90, ]
write.csv(strict, file.path(PROJECT_ROOT, "05_results/03_stability/strict_consensus_genes_cohort_direction.csv"), row.names = FALSE)
cat("=== strict consensus (freq>=0.8 & cohort-direction>=0.9) ===\n")
print(strict[, c("gene","consensus_freq","direction_cohort","direction_consistency","meta_logFC")])
cat("\n=== top 20 ===\n")
print(head(stab[, c("gene","consensus_freq","direction_cohort","meta_logFC")], 20))
