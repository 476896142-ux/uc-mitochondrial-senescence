# Run from the public repository root; set PROJECT_ROOT to your local analysis directory.
source("scripts/_config.R")

# =====================================================================
# 03_stability_selection.R
# Stability selection on the candidate mito-senescence genes using the
# three discovery cohorts (cohort-stratified bootstrap).
# Per bootstrap: LASSO + Random Forest + linear SVM-RFE; consensus if >=2/3.
# Keep genes with consensus frequency >=80% and direction consistency >=90%.
# =====================================================================

suppressPackageStartupMessages({
  library(glmnet); library(randomForest); library(e1071)
})

set.seed(20261130)

in_dir  <- file.path(PROJECT_ROOT, "02_data/preprocessed_discovery")
out_dir <- file.path(PROJECT_ROOT, "05_results/03_stability")
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

cohorts <- c("GSE75214", "GSE87466", "GSE38713")
cand <- toupper(trimws(read.csv(file.path(PROJECT_ROOT, "03_gene_sets/candidate_mito_senescence_genes.csv"))$gene))
meta <- read.csv(file.path(PROJECT_ROOT, "05_results/01_meta/meta_all_genes.csv"), stringsAsFactors = FALSE)
meta$gene <- toupper(meta$gene)

# ---- assemble pooled cohort-standardized matrix --------------------------
mats <- list(); labels <- list(); cohort_ids <- list()
for (g in cohorts) {
  expr <- readRDS(file.path(in_dir, paste0(g, "_expr.rds")))
  ph <- read.csv(file.path(in_dir, paste0(g, "_pheno.csv")), stringsAsFactors = FALSE)
  ph <- ph[match(colnames(expr), ph$sample_id), , drop = FALSE]
  genes_here <- intersect(cand, rownames(expr))
  sub <- expr[genes_here, , drop = FALSE]
  # gene-wise z-score within cohort
  sub <- t(scale(t(sub)))
  mats[[g]] <- sub
  labels[[g]] <- ifelse(ph$group == "UC", 1L, 0L)
  cohort_ids[[g]] <- rep(g, ncol(sub))
}

common <- Reduce(intersect, lapply(mats, rownames))
cat("candidate genes present in all 3 cohorts:", length(common), "\n")
X_list <- lapply(mats, function(m) t(m[common, , drop = FALSE]))
X <- do.call(rbind, X_list)
y <- unlist(labels, use.names = FALSE)
coh <- unlist(cohort_ids, use.names = FALSE)
cat("pooled samples:", nrow(X), " features:", ncol(X), "\n")

# meta direction (for direction consistency)
meta_dir <- setNames(sign(meta$meta_logFC[match(common, meta$gene)]), common)

# ---- stratified bootstrap -------------------------------------------------
B <- 1000
strata <- paste(coh, y)
strata_idx <- split(seq_along(y), strata)

select_lasso <- function(Xb, yb, lambda_fixed) {
  fit <- glmnet::glmnet(Xb, yb, family = "binomial", alpha = 1, lambda = lambda_fixed)
  cf <- as.matrix(coef(fit))[-1, 1]
  names(cf)[cf != 0]
}
select_rf <- function(Xb, yb) {
  rf <- randomForest::randomForest(x = Xb, y = factor(yb), ntree = 400, importance = TRUE)
  imp <- randomForest::importance(rf, type = 1)[, 1]
  k <- max(5, round(0.2 * length(imp)))
  names(sort(imp, decreasing = TRUE))[1:k]
}
select_svmrfe <- function(Xb, yb, min_features = 5, step = 0.2) {
  feats <- colnames(Xb)
  repeat {
    if (length(feats) <= min_features) break
    fit <- e1071::svm(x = Xb[, feats, drop = FALSE], y = factor(yb),
                      kernel = "linear", scale = FALSE)
    w <- drop(t(fit$coefs) %*% fit$SV)
    names(w) <- feats
    n_remove <- max(1L, floor(length(feats) * step))
    drop_feats <- names(sort(abs(w)))[1:n_remove]
    feats <- setdiff(feats, drop_feats)
  }
  feats
}

# fixed lambda from full data (keeps bootstrap fast)
cv0 <- glmnet::cv.glmnet(X, y, family = "binomial", alpha = 1, nfolds = 5)
lambda_fixed <- cv0$lambda.min
cat("LASSO lambda.min:", signif(lambda_fixed, 4), "\n")

consensus_freq <- setNames(rep(0, length(common)), common)
dir_match <- setNames(rep(0, length(common)), common)

pb <- txtProgressBar(min = 0, max = B, style = 3)
for (b in 1:B) {
  idx <- unlist(lapply(strata_idx, function(ix) sample(ix, length(ix), replace = TRUE)))
  Xb <- X[idx, , drop = FALSE]; yb <- y[idx]
  sL <- tryCatch(select_lasso(Xb, yb, lambda_fixed), error = function(e) character(0))
  sR <- tryCatch(select_rf(Xb, yb), error = function(e) character(0))
  sS <- tryCatch(select_svmrfe(Xb, yb), error = function(e) character(0))
  votes <- table(c(sL, sR, sS))
  cons <- names(votes)[votes >= 2]
  consensus_freq[cons] <- consensus_freq[cons] + 1
  # direction: resampled UC-vs-control mean difference vs meta direction
  xb_uc <- colMeans(Xb[yb == 1, cons, drop = FALSE])
  xb_ct <- colMeans(Xb[yb == 0, cons, drop = FALSE])
  d <- sign(xb_uc - xb_ct)
  ok <- names(d)[d == meta_dir[names(d)]]
  dir_match[ok] <- dir_match[ok] + 1
  setTxtProgressBar(pb, b)
}
close(pb)

res <- data.frame(
  gene = common,
  consensus_freq = consensus_freq / B,
  direction_consistency = dir_match / B,
  meta_logFC = meta$meta_logFC[match(common, meta$gene)],
  stringsAsFactors = FALSE
)
res <- res[order(-res$consensus_freq, -res$direction_consistency), ]
write.csv(res, file.path(out_dir, "stability_results.csv"), row.names = FALSE)

strict <- res[res$consensus_freq >= 0.80 & res$direction_consistency >= 0.90, ]
write.csv(strict, file.path(out_dir, "strict_consensus_genes.csv"), row.names = FALSE)
cat("\n=== strict consensus (freq>=0.8 & direction>=0.9) ===\n")
print(strict)
cat("\n=== top 20 by consensus frequency ===\n")
print(head(res, 20))
