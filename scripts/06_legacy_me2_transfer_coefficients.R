# Run from the public repository root; set PROJECT_ROOT to your local analysis directory.
source("scripts/_config.R")

# Fit the discovery model (MTHFD2 + ME2) once and export coefficients for external validation.
suppressPackageStartupMessages({ library(glmnet) })
set.seed(20261130)
in_dir <- file.path(PROJECT_ROOT, "02_data/preprocessed_discovery")
out_dir <- file.path(PROJECT_ROOT, "05_results/04_model")
cohorts <- c("GSE75214","GSE87466","GSE38713")
genes <- c("MTHFD2","ME2")

Xl <- list(); yl <- list()
for (g in cohorts) {
  expr <- readRDS(file.path(in_dir, paste0(g, "_expr.rds")))
  ph <- read.csv(file.path(in_dir, paste0(g, "_pheno.csv")), stringsAsFactors = FALSE)
  ph <- ph[match(colnames(expr), ph$sample_id), , drop = FALSE]
  sub <- t(scale(t(expr[genes, , drop = FALSE])))
  Xl[[g]] <- t(sub)
  yl[[g]] <- ifelse(ph$group == "UC", 1L, 0L)
}
X <- do.call(rbind, Xl); y <- unlist(yl)
colnames(X) <- genes

fit <- cv.glmnet(X, y, family = "binomial", alpha = 0, nfolds = 5, standardize = FALSE)
cf <- as.matrix(coef(fit, s = "lambda.min"))
coef_df <- data.frame(term = rownames(cf), beta = as.numeric(cf[,1]), stringsAsFactors = FALSE)
write.csv(coef_df, file.path(out_dir, "model_coefficients.csv"), row.names = FALSE)
cat("lambda.min:", fit$lambda.min, "\n")
print(coef_df)
