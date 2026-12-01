# Run from the public repository root; set PROJECT_ROOT to your local analysis directory.
source("scripts/_config.R")

# External validation: GSE193677 (MSCCR), RNA-seq counts, patient-level
suppressPackageStartupMessages({
  library(GEOquery); library(data.table); library(org.Hs.eg.db); library(AnnotationDbi); library(pROC)
})
set.seed(20261130)

counts_gz <- file.path(PROJECT_ROOT, "02_data/GSE193677/GSE193677_MSCCR_Biopsy_counts.txt.gz")
series_gz <- file.path(PROJECT_ROOT, "02_data/GSE193677/GSE193677_series_matrix.txt.gz")
out_dir <- file.path(PROJECT_ROOT, "05_results/07_validation")
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
coefs <- read.csv(file.path(PROJECT_ROOT, "05_results/04_model/model_coefficients.csv"))
b <- setNames(coefs$beta, coefs$term)

gset <- getGEO(filename = series_gz, getGPL = FALSE)
if (length(gset) > 1) gset <- gset[[1]]
pd <- pData(gset)
meta_txt <- apply(pd, 1, function(r) paste(r, collapse = " | "))
title <- as.character(pd$title)
df <- data.frame(
  gsm = rownames(pd),
  key = sub(",.*$", "", title),
  patient = sub(".*(reGRID_[0-9]+).*", "\\1", title),
  disease = sub(".*ibd_disease: ([A-Za-z]+).*", "\\1", meta_txt),
  region  = sub(".*regionre: ([A-Za-z]+).*", "\\1", meta_txt),
  state   = sub(".*typere: ([A-Za-z]+).*", "\\1", meta_txt),
  stringsAsFactors = FALSE
)
cat("disease:\n"); print(table(df$disease))
cat("region:\n"); print(table(df$region))
cat("state:\n"); print(table(df$state))

colon_regions <- setdiff(unique(df$region), "Ileum")
d <- df[df$disease %in% c("UC","Control") & df$region %in% colon_regions, ]
d$priority <- ifelse(d$disease == "UC" & d$state == "I", 1,
              ifelse(d$state == "NonI", 2, 3))
d <- d[order(d$patient, d$priority), ]
d <- d[!duplicated(d$patient), ]
cat("selected:", nrow(d), " UC=", sum(d$disease=="UC"), " Control=", sum(d$disease=="Control"), "\n")

con <- gzfile(counts_gz, "rt")
first_line <- readLines(con, n = 1)
close(con)
header <- scan(text = first_line, what = character(), quiet = TRUE)
cat("header columns:", length(header), "\n")
sel_idx <- match(d$key, header)
if (any(is.na(sel_idx))) stop("selected samples not found in counts header")
cols <- c(1, sel_idx + 1)
counts <- data.table::fread(counts_gz, skip = 1, header = FALSE, select = cols, sep = " ",
                            quote = '"',
                            showProgress = FALSE, data.table = FALSE)
gene_ids <- counts[[1]]
mat <- as.matrix(counts[, -1, drop = FALSE])
colnames(mat) <- header[sel_idx]
rownames(mat) <- gene_ids
rm(counts); gc()

ens <- sub("\\..*$", "", rownames(mat))
sym <- AnnotationDbi::mapIds(org.Hs.eg.db, keys = ens, column = "SYMBOL",
                             keytype = "ENSEMBL", multiVals = "first")
keep <- !is.na(sym)
mat <- mat[keep, , drop = FALSE]
sym <- sym[keep]
avg <- rowMeans(mat)
ord <- order(sym, -avg)
mat <- mat[ord, ]; sym <- sym[ord]
first <- !duplicated(sym)
mat <- mat[first, , drop = FALSE]; rownames(mat) <- sym[first]
cat("genes:", nrow(mat), "\n")

cpm <- t(t(mat) / colSums(mat)) * 1e6
lcpm <- log2(cpm + 1)
z <- t(scale(t(lcpm[c("MTHFD2","ME2","COX5B"), , drop = FALSE])))
lp <- b["(Intercept)"] + b["MTHFD2"] * z["MTHFD2", ] + b["ME2"] * z["ME2", ]
prob <- 1 / (1 + exp(-lp))
y <- ifelse(d$disease == "UC", 1L, 0L)

roc_obj <- roc(y, prob, quiet = TRUE)
auc_val <- as.numeric(auc(roc_obj))
ci <- as.numeric(ci.auc(roc_obj))
brier <- mean((prob - y)^2)
cal <- glm(y ~ qlogis(pmin(pmax(prob, 1e-6), 1 - 1e-6)), family = binomial)
cat("\nGSE193677 AUC:", round(auc_val,4), " 95% CI:", round(ci[1],4), "-", round(ci[3],4), "\n")
cat("Brier:", round(brier,4), " calibration slope:", round(coef(cal)[2],4), "\n")
cat("MTHFD2 z UC/ctrl:", round(mean(z["MTHFD2", y==1]),3), "/", round(mean(z["MTHFD2", y==0]),3), "\n")
cat("ME2 z UC/ctrl:", round(mean(z["ME2", y==1]),3), "/", round(mean(z["ME2", y==0]),3), "\n")

res <- data.frame(dataset="GSE193677", n_UC=sum(y==1), n_ctrl=sum(y==0),
                  AUC=auc_val, CI_low=ci[1], CI_high=ci[3], Brier=brier,
                  cal_slope=as.numeric(coef(cal)[2]))
write.csv(res, file.path(out_dir, "GSE193677_validation.csv"), row.names = FALSE)
write.csv(data.frame(sample=colnames(mat), disease=d$disease, patient=d$patient,
                     region=d$region, state=d$state, prob=prob,
                     MTHFD2_z=z["MTHFD2",], ME2_z=z["ME2",], COX5B_z=z["COX5B",]),
          file.path(out_dir, "GSE193677_sample_scores.csv"), row.names = FALSE)
