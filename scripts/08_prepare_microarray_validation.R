# Run from the public repository root; set PROJECT_ROOT to your local analysis directory.
source("scripts/_config.R")

# External validation on microarray cohorts: GSE16879 (GPL570), GSE179285 (GPL6480)
suppressPackageStartupMessages({ library(GEOquery); library(pROC) })
out_dir <- file.path(PROJECT_ROOT, "05_results/07_validation")
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
coefs <- read.csv(file.path(PROJECT_ROOT, "05_results/04_model/model_coefficients.csv"))
b <- setNames(coefs$beta, coefs$term)
gpl_dir <- file.path(PROJECT_ROOT, "02_data/GPL")

load_gpl_annot <- function(gz_path) {
  lines <- readLines(gzfile(gz_path), warn = FALSE)
  hdr <- which(grepl("^ID\t", lines) & grepl("Gene symbol", lines))[1]
  if (is.na(hdr)) stop("annot header not found: ", gz_path)
  tab <- read.delim(text = paste(lines[hdr:length(lines)], collapse = "\n"),
                    header = TRUE, sep = "\t", quote = "", comment.char = "",
                    check.names = FALSE, colClasses = "character")
  data.frame(ID = tab[["ID"]], symbol = tab[["Gene symbol"]], stringsAsFactors = FALSE)
}

to_symbol <- function(expr, ids_sym) {
  m <- ids_sym$symbol[match(rownames(expr), ids_sym$ID)]
  keep <- !is.na(m) & trimws(m) != ""
  expr <- expr[keep, , drop = FALSE]; m <- toupper(trimws(m[keep]))
  avg <- rowMeans(expr, na.rm = TRUE); ord <- order(m, -avg)
  expr <- expr[ord, , drop = FALSE]; m <- m[ord]
  first <- !duplicated(m); expr <- expr[first, , drop = FALSE]
  rownames(expr) <- m[first]; expr
}

apply_model <- function(expr, y, tag, group = NULL) {
  z <- t(scale(t(expr[c("MTHFD2","ME2","COX5B"), , drop = FALSE])))
  lp <- b["(Intercept)"] + b["MTHFD2"] * z["MTHFD2", ] + b["ME2"] * z["ME2", ]
  prob <- 1 / (1 + exp(-lp))
  ro <- roc(y, prob, quiet = TRUE)
  ci <- as.numeric(ci.auc(ro))
  brier <- mean((prob - y)^2)
  cal <- glm(y ~ qlogis(pmin(pmax(prob, 1e-6), 1 - 1e-6)), family = binomial)
  cat(sprintf("\n%s AUC=%.4f (%.4f-%.4f) Brier=%.3f cal_slope=%.3f n=%d/%d\n",
              tag, as.numeric(auc(ro)), ci[1], ci[3], brier, coef(cal)[2],
              sum(y==1), sum(y==0)))
  list(
    summary = data.frame(dataset=tag, n_UC=sum(y==1), n_ctrl=sum(y==0),
                         AUC=as.numeric(auc(ro)), CI_low=ci[1], CI_high=ci[3],
                         Brier=brier, cal_slope=as.numeric(coef(cal)[2]),
                         stringsAsFactors = FALSE),
    scores = data.frame(dataset=tag, sample=colnames(expr), y=y, prob=prob, group=group,
                        MTHFD2_z=z["MTHFD2",], ME2_z=z["ME2",], COX5B_z=z["COX5B",],
                        stringsAsFactors = FALSE)
  )
}

## GSE16879
x <- getGEO(filename = file.path(PROJECT_ROOT, "02_data/GSE16879/GSE16879_series_matrix.txt.gz"), getGPL = FALSE)
if (length(x) > 1) x <- x[[1]]
expr <- exprs(x); meta <- apply(pData(x), 1, function(r) paste(r, collapse = " | "))
is_uc <- grepl("disease: UC", meta) & grepl("Before first infliximab treatment", meta) &
         grepl("Colonic mucosal biopsy", meta)
is_ctrl <- grepl("disease: Control", meta) & grepl("Colonic mucosal biopsy", meta)
cat("GSE16879 selected UC/ctrl:", sum(is_uc), "/", sum(is_ctrl), "\n")
sel <- is_uc | is_ctrl
expr <- expr[, sel, drop = FALSE]; y <- ifelse(is_uc[sel], 1L, 0L)
suppressPackageStartupMessages(library(hgu133plus2.db))
sym <- AnnotationDbi::mapIds(hgu133plus2.db, keys = rownames(expr), column = "SYMBOL",
                             keytype = "PROBEID", multiVals = "first")
expr <- to_symbol(expr, data.frame(ID = names(sym), symbol = as.character(sym)))
a1 <- apply_model(expr, y, "GSE16879", group = ifelse(y == 1, "UC baseline", "Control"))

## GSE179285
x2 <- getGEO(filename = file.path(PROJECT_ROOT, "02_data/GSE179285/GSE179285_series_matrix.txt.gz"), getGPL = FALSE)
if (length(x2) > 1) x2 <- x2[[1]]
expr2 <- exprs(x2); pd2 <- pData(x2)
meta2 <- apply(pd2, 1, function(r) paste(r, collapse = " | "))
patient <- sub("_.*$", "", as.character(pd2$title))
is_uc2 <- grepl("diagnosis: Ulcerative colitis", meta2) & grepl("tissue: Colon", meta2)
is_ctrl2 <- grepl("diagnosis: Healthy control", meta2) & grepl("tissue: Colon", meta2)
d2 <- data.frame(idx = seq_along(meta2), patient = patient, uc = is_uc2, ctrl = is_ctrl2,
                 inflamed = grepl("inflammation: Inflamed", meta2), stringsAsFactors = FALSE)
d2 <- d2[d2$uc | d2$ctrl, ]
d2$priority <- ifelse(d2$uc & d2$inflamed, 1, ifelse(d2$uc & !d2$inflamed, 2, 3))
d2 <- d2[order(d2$patient, d2$priority), ]
d2 <- d2[!duplicated(d2$patient), ]
cat("GSE179285 selected UC/ctrl:", sum(d2$uc), "/", sum(d2$ctrl), "\n")
expr2 <- expr2[, d2$idx, drop = FALSE]; y2 <- ifelse(d2$uc, 1L, 0L)
expr2 <- to_symbol(expr2, load_gpl_annot(file.path(gpl_dir, "GPL6480.annot.gz")))
a2 <- apply_model(expr2, y2, "GSE179285",
                  group = ifelse(d2$uc, ifelse(d2$inflamed, "UC inflamed", "UC uninflamed"), "Control"))

write.csv(rbind(a1$summary, a2$summary), file.path(out_dir, "microarray_validation.csv"), row.names = FALSE)
write.csv(rbind(a1$scores, a2$scores), file.path(out_dir, "microarray_scores.csv"), row.names = FALSE)
