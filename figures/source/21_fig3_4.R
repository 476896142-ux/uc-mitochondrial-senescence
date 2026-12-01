# Input preparation retained from the original analysis; plot and file-writing blocks omitted.
suppressPackageStartupMessages(library(pROC))
msr <- c("CAT","ME2","SLC25A5","NBR1","PINK1","COX5B","MTHFD2","GPX4","UCP2","MAVS")
meta <- read.csv(file.path(root,"05_results/01_meta/meta_all_genes.csv"), stringsAsFactors = FALSE)
meta$gene <- toupper(meta$gene)

cohorts <- c("GSE75214","GSE87466","GSE38713")

Xl <- list(); yl <- list(); cl <- list()
for (g in cohorts) {
  e <- load_expr(g); ph <- load_pheno(g)
  ph <- ph[match(colnames(e), ph$sample_id), ]
  sub <- t(scale(t(e[c("MTHFD2","COX5B"), , drop = FALSE])))
  Xl[[g]] <- t(sub); yl[[g]] <- ifelse(ph$group == "UC", 1L, 0L); cl[[g]] <- rep(g, ncol(sub))
}
X <- do.call(rbind, Xl); y <- unlist(yl); coh <- unlist(cl); colnames(X) <- c("MTHFD2","COX5B")
dd <- data.frame(y = y, MTHFD2 = X[,1], COX5B = X[,2], cohort = coh)

loco <- sapply(cohorts, function(hold) {
  tr <- coh != hold
  f <- glm(y ~ MTHFD2 + COX5B, data = dd[tr, ], family = binomial)
  p <- predict(f, newdata = dd[!tr, ], type = "response")
  as.numeric(auc(roc(y[!tr], p, quiet = TRUE)))
})

set.seed(20261130)
B <- 200
app <- as.numeric(auc(roc(y, predict(glm(y ~ MTHFD2 + COX5B, data = dd, family = binomial), type = "response"), quiet = TRUE)))
strat <- split(seq_along(y), paste(coh, y)); opt <- numeric(B)
for (b in 1:B) {
  idx <- unlist(lapply(strat, function(ix) sample(ix, length(ix), replace = TRUE)))
  fb <- glm(y ~ MTHFD2 + COX5B, data = dd[idx, ], family = binomial)
  ptr <- predict(fb, newdata = dd[idx, ], type = "response")
  pte <- predict(fb, newdata = dd, type = "response")
  opt[b] <- as.numeric(auc(roc(y[idx], ptr, quiet = TRUE))) - as.numeric(auc(roc(y, pte, quiet = TRUE)))
}
