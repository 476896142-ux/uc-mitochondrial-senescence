# Run from the public repository root; set PROJECT_ROOT to your local analysis directory.
source("scripts/_config.R")

# =====================================================================
# 01_差异表达与随机效应meta.R
# 作用：三个发现队列分别 limma DEG（UC vs control），再用 metafor 做随机效应 meta。
# 阈值（V2 大纲）：Meta BH-FDR < 0.05 且 |meta logFC| > 0.5。
# 前置：先运行 00 脚本。
# =====================================================================

suppressPackageStartupMessages({ library(limma); library(metafor) })

in_dir  <- file.path(PROJECT_ROOT, "02_data/preprocessed_discovery")
out_dir <- file.path(PROJECT_ROOT, "05_results/01_meta")
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

cohorts <- c("GSE75214", "GSE87466", "GSE38713")

expr_list  <- lapply(cohorts, function(g) readRDS(file.path(in_dir, paste0(g, "_expr.rds"))))
names(expr_list) <- cohorts
pheno_list <- lapply(cohorts, function(g) read.csv(file.path(in_dir, paste0(g, "_pheno.csv")), stringsAsFactors = FALSE))
names(pheno_list) <- cohorts

# ---------- 1. 队列内 limma ----------
run_deg <- function(g) {
  expr  <- expr_list[[g]]
  pheno <- pheno_list[[g]][match(colnames(expr), pheno_list[[g]]$sample_id), , drop = FALSE]
  group <- factor(pheno$group, levels = c("control", "UC"))
  design <- model.matrix(~ group); colnames(design)[2] <- "groupUC"
  fit  <- eBayes(lmFit(expr, design))
  se   <- sqrt(fit$s2.post) * fit$stdev.unscaled[, "groupUC"]
  res  <- data.frame(
    gene    = rownames(expr),
    logFC   = fit$coefficients[, "groupUC"],
    se      = se,
    t       = fit$t[, "groupUC"],
    P.Value = fit$p.value[, "groupUC"],
    stringsAsFactors = FALSE
  )
  res$BH.FDR <- p.adjust(res$P.Value, method = "BH")
  res <- res[order(res$P.Value), ]
  write.csv(res, file.path(out_dir, paste0(g, "_limma_deg.csv")), row.names = FALSE)
  cat(sprintf("[limma] %s: %d 基因\n", g, nrow(res)))
  res
}

deg_list <- lapply(cohorts, run_deg)
names(deg_list) <- cohorts

# ---------- 2. 随机效应 meta ----------
common <- Reduce(intersect, lapply(deg_list, function(d) d$gene))
cat("[meta] 三队列共同基因数:", length(common), "\n")

meta_rows <- lapply(common, function(gene_name) {
  yi  <- sapply(deg_list, function(d) d$logFC[d$gene == gene_name])
  sei <- sapply(deg_list, function(d) d$se[d$gene == gene_name])
  fit <- tryCatch(rma(yi = yi, sei = sei, method = "REML", control = list(maxiter = 200)),
                  error = function(e) NULL)
  if (is.null(fit)) return(NULL)
  data.frame(gene = gene_name,
             meta_logFC = fit$b[1, 1], meta_se = fit$se[1], meta_z = fit$zval[1],
             meta_P = fit$pval[1], Q = fit$QE, Q_p = fit$QEp, I2 = fit$I2,
             tau2 = fit$tau2, stringsAsFactors = FALSE)
})

meta_df <- do.call(rbind, meta_rows[!vapply(meta_rows, is.null, logical(1))])
meta_df$meta_BH.FDR <- p.adjust(meta_df$meta_P, method = "BH")
meta_df <- meta_df[order(meta_df$meta_P), ]

for (g in cohorts) {
  meta_df[[paste0(g, "_logFC")]] <- deg_list[[g]]$logFC[match(meta_df$gene, deg_list[[g]]$gene)]
}

meta_deg <- meta_df[meta_df$meta_BH.FDR < 0.05 & abs(meta_df$meta_logFC) > 0.5, ]
cat(sprintf("[meta] Meta-DEG (FDR<0.05 且 |logFC|>0.5): %d 个\n", nrow(meta_deg)))

write.csv(meta_df,  file.path(out_dir, "meta_all_genes.csv"), row.names = FALSE)
write.csv(meta_deg, file.path(out_dir, "meta_DEG.csv"), row.names = FALSE)
print(head(meta_df[, c("gene", "meta_logFC", "meta_P", "meta_BH.FDR", "I2")], 20))
cat("=== 完成。结果: ", out_dir, " ===\n")
