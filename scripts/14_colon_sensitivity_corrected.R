# Run from the public repository root; set PROJECT_ROOT to your local analysis directory.
source("scripts/_config.R")

# Sensitivity analysis: GSE75214 colon-only controls (11) instead of 22 (11 ileal)
suppressPackageStartupMessages({
  library(GEOquery); library(limma); library(metafor); library(pROC); library(glmnet)
})
set.seed(20261130)
out_dir <- file.path(PROJECT_ROOT, "05_results/14_sensitivity_colon_corrected")
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
cohorts <- c("GSE75214","GSE87466","GSE38713")
msr <- c("CAT","ME2","SLC25A5","NBR1","PINK1","COX5B","MTHFD2","GPX4","UCP2","MAVS")

# ---- preprocess GSE75214 (colon-only controls) ----
x <- getGEO(filename = file.path(PROJECT_ROOT, "02_data/series_matrix/GSE75214_series_matrix.txt.gz"), getGPL = FALSE)
if (length(x) > 1) x <- x[[1]]
expr <- exprs(x); meta <- apply(pData(x), 1, function(r) paste(r, collapse = " | "))
is_uc <- grepl("colonic mucosa of active UC|colonic mucosa of inactive UC", meta, ignore.case = TRUE)
is_ctrl <- grepl("normal colonic mucosa of control", meta, ignore.case = TRUE)
cat("colon-only: UC=", sum(is_uc), " control=", sum(is_ctrl), "\n")
stopifnot(sum(is_uc) == 97, sum(is_ctrl) == 11)
sel <- is_uc | is_ctrl
expr <- expr[, sel, drop = FALSE]
y752 <- ifelse(is_uc[sel], "UC", "control")

db <- getExportedValue("hugene10sttranscriptcluster.db", "hugene10sttranscriptcluster.db")
sym <- AnnotationDbi::mapIds(db, keys = rownames(expr), column = "SYMBOL", keytype = "PROBEID", multiVals = "first")
keep <- !is.na(sym) & trimws(as.character(sym)) != ""
expr <- expr[keep, , drop = FALSE]; sym <- toupper(trimws(as.character(sym[keep])))
avg <- rowMeans(expr, na.rm = TRUE); ord <- order(sym, -avg)
expr <- expr[ord, , drop = FALSE]; sym <- sym[ord]
first <- !duplicated(sym); expr <- expr[first, , drop = FALSE]; rownames(expr) <- sym[first]
if (max(expr, na.rm = TRUE) > 100) expr <- log2(expr + 1)
expr <- sweep(expr, 2, apply(expr, 2, median, na.rm = TRUE), "-")
med <- apply(expr, 1, median, na.rm = TRUE); vr <- apply(expr, 1, var, na.rm = TRUE)
expr <- expr[med >= quantile(med, 0.25, na.rm = TRUE) & vr >= quantile(vr, 0.25, na.rm = TRUE), , drop = FALSE]
saveRDS(expr, file.path(out_dir, "GSE75214_expr_colononly.rds"))
write.csv(data.frame(sample_id = colnames(expr), group = y752), file.path(out_dir, "GSE75214_pheno_colononly.csv"), row.names = FALSE)
cat("genes:", nrow(expr), " samples:", ncol(expr), "\n")

# limma for GSE75214 sensitivity
design <- model.matrix(~ factor(y752, levels = c("control","UC")))
colnames(design)[2] <- "groupUC"
fit <- eBayes(lmFit(expr, design))
se <- sqrt(fit$s2.post) * fit$stdev.unscaled[, "groupUC"]
d752 <- data.frame(gene = rownames(expr), logFC = fit$coefficients[, "groupUC"], se = se,
                   t = fit$t[, "groupUC"], P.Value = fit$p.value[, "groupUC"], stringsAsFactors = FALSE)
d752$BH.FDR <- p.adjust(d752$P.Value, "BH")

deg_list <- list(GSE75214 = d752)
for (g in c("GSE87466","GSE38713")) {
  deg_list[[g]] <- read.csv(file.path(file.path(PROJECT_ROOT, "05_results/01_meta"), paste0(g, "_limma_deg.csv")), stringsAsFactors = FALSE)
}

common <- Reduce(intersect, lapply(deg_list, function(d) d$gene))
rows <- lapply(common, function(gene) {
  yi <- sapply(deg_list, function(d) d$logFC[d$gene == gene])
  sei <- sapply(deg_list, function(d) d$se[d$gene == gene])
  f <- tryCatch(rma(yi = yi, sei = sei, method = "REML", control = list(maxiter = 200)), error = function(e) NULL)
  if (is.null(f)) return(NULL)
  data.frame(gene = gene, meta_logFC = f$b[1,1], meta_P = f$pval[1], I2 = f$I2, stringsAsFactors = FALSE)
})
meta_s <- do.call(rbind, rows[!vapply(rows, is.null, logical(1))])
meta_s$FDR <- p.adjust(meta_s$meta_P, "BH")
meta_s <- meta_s[order(meta_s$meta_P), ]
write.csv(meta_s, file.path(out_dir, "meta_sensitivity.csv"), row.names = FALSE)

meta_deg <- meta_s[meta_s$FDR < 0.05 & abs(meta_s$meta_logFC) > 0.5, ]
cat("sensitivity Meta-DEG:", nrow(meta_deg), "\n")
cat("\nMTHFD2/ME2:\n")
print(meta_s[meta_s$gene %in% c("MTHFD2","ME2"), ])
cat("\nMSR-DEG status under sensitivity:\n")
print(meta_s[meta_s$gene %in% msr, ])

# model AUC on sensitivity discovery set
X <- list(); y <- list()
for (g in cohorts) {
  if (g == "GSE75214") {
    e <- readRDS(file.path(out_dir, "GSE75214_expr_colononly.rds"))
    ph <- read.csv(file.path(out_dir, "GSE75214_pheno_colononly.csv"))
  } else {
    e <- readRDS(file.path(file.path(PROJECT_ROOT, "02_data/preprocessed_discovery"), paste0(g, "_expr.rds")))
    ph <- read.csv(file.path(file.path(PROJECT_ROOT, "02_data/preprocessed_discovery"), paste0(g, "_pheno.csv")))
  }
  ph <- ph[match(colnames(e), ph$sample_id), , drop = FALSE]
  sub <- t(scale(t(e[c("MTHFD2","ME2"), , drop = FALSE])))
  X[[g]] <- t(sub); y[[g]] <- ifelse(ph$group == "UC", 1L, 0L)
}
X <- do.call(rbind, X); y <- unlist(y); colnames(X) <- c("MTHFD2","ME2")
fitm <- glm(y ~ MTHFD2 + ME2, data = data.frame(y = y, X), family = binomial)
prob <- predict(fitm, type = "response")
ro <- roc(y, prob, quiet = TRUE)
cat("\nsensitivity model AUC:", round(as.numeric(auc(ro)), 4), "\n")
write.csv(data.frame(model = "MTHFD2+ME2", n = length(y), n_UC = sum(y), n_ctrl = sum(1-y),
                     AUC = as.numeric(auc(ro))),
          file.path(out_dir, "sensitivity_model.csv"), row.names = FALSE)

