# Run from the public repository root; set PROJECT_ROOT to your local analysis directory.
source("scripts/_config.R")

# =====================================================================
# 00b_preprocess_discovery.R
# Preprocess discovery cohorts from local GEO series matrices:
#   parse -> classify(group) -> annotate probe->symbol -> log2 + median -> filter
# Annotation sources:
#   GSE38713 (GPL570)   : hgu133plus2.db (Bioconductor)
#   GSE87466 (GPL13158) : 02_data/GPL/GPL13158.annot.gz
#   GSE75214 (GPL6244)  : 02_data/GPL/GPL6244.annot.gz (if downloaded)
# =====================================================================

suppressPackageStartupMessages({ library(GEOquery); library(limma) })

data_dir   <- file.path(PROJECT_ROOT, "02_data")
matrix_dir <- file.path(data_dir, "series_matrix")
gpl_dir    <- file.path(data_dir, "GPL")
out_dir    <- file.path(data_dir, "preprocessed_discovery")
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

expected <- list(
  GSE38713 = c(UC = 15L, control = 13L),
  GSE87466 = c(UC = 87L, control = 21L),
  GSE75214 = c(UC = 97L, control = 22L)
)

# ---- helpers -------------------------------------------------------------
read_matrix <- function(gse) {
  f <- file.path(matrix_dir, paste0(gse, "_series_matrix.txt.gz"))
  if (!file.exists(f)) stop("missing ", f)
  gset <- getGEO(filename = f, getGPL = FALSE)
  if (length(gset) > 1) gset <- gset[[1]]
  list(expr = exprs(gset), pheno = pData(gset), platform = gset@annotation)
}

load_gpl_annot <- function(gz_path) {
  if (!file.exists(gz_path)) stop("missing annot: ", gz_path)
  lines <- readLines(gzfile(gz_path), warn = FALSE)
  hdr_idx <- which(grepl("^ID\t", lines) & grepl("Gene symbol", lines))[1]
  if (is.na(hdr_idx)) stop("annot header not found: ", gz_path)
  tab <- read.delim(text = paste(lines[hdr_idx:length(lines)], collapse = "\n"),
                    header = TRUE, sep = "\t", quote = "", comment.char = "",
                    check.names = FALSE, colClasses = "character")
  sym_col <- intersect(c("Gene symbol", "Gene Symbol", "Symbol"), colnames(tab))[1]
  if (is.na(sym_col)) stop("Gene symbol column not found: ", gz_path)
  data.frame(ID = tab[["ID"]], symbol = tab[[sym_col]], stringsAsFactors = FALSE)
}

annotate <- function(gse, expr) {
  if (gse == "GSE38713") {
    suppressPackageStartupMessages(library(hgu133plus2.db))
    sym <- AnnotationDbi::mapIds(hgu133plus2.db, keys = rownames(expr),
                                 column = "SYMBOL", keytype = "PROBEID",
                                 multiVals = "first")
    map <- data.frame(ID = names(sym), symbol = as.character(sym), stringsAsFactors = FALSE)
  } else if (gse == "GSE87466") {
    map <- load_gpl_annot(file.path(gpl_dir, "GPL13158.annot.gz"))
  } else if (gse == "GSE75214") {
    if (requireNamespace("hugene10sttranscriptcluster.db", quietly = TRUE)) {
      db <- getExportedValue("hugene10sttranscriptcluster.db", "hugene10sttranscriptcluster.db")
      sym <- AnnotationDbi::mapIds(db, keys = rownames(expr),
                                   column = "SYMBOL", keytype = "PROBEID",
                                   multiVals = "first")
      map <- data.frame(ID = names(sym), symbol = as.character(sym), stringsAsFactors = FALSE)
    } else {
      map <- load_gpl_annot(file.path(gpl_dir, "GPL6244.annot.gz"))
    }
  } else stop("unknown cohort: ", gse)
  m <- map$symbol[match(rownames(expr), map$ID)]
  keep <- !is.na(m) & trimws(m) != ""
  expr <- expr[keep, , drop = FALSE]
  m <- toupper(trimws(m[keep]))
  avg <- rowMeans(expr, na.rm = TRUE)
  ord <- order(m, -avg)
  expr <- expr[ord, , drop = FALSE]; m <- m[ord]
  first <- !duplicated(m)
  expr <- expr[first, , drop = FALSE]
  rownames(expr) <- m[first]
  expr
}

classify <- function(gse, pheno) {
  meta <- apply(pheno, 1, function(r) paste(r, collapse = " | "))
  if (gse == "GSE38713") {
    uc <- grepl("active disease \\(involved mucosa\\)", meta, ignore.case = TRUE)
    ctrl <- grepl("non-inflammatory control", meta, ignore.case = TRUE)
  } else if (gse == "GSE87466") {
    uc <- grepl("disease: Ulcerative Colitis", meta, ignore.case = TRUE)
    ctrl <- grepl("disease: Normal", meta, ignore.case = TRUE)
  } else if (gse == "GSE75214") {
    # Outline-compatible: 97 colonic UC vs 22 controls (11 colonic + 11 ileal).
    # NOTE: the 11 ileal controls mix tissue types; a colon-only (11 controls)
    # sensitivity analysis should be reported separately.
    uc <- grepl("colonic mucosa of active UC|colonic mucosa of inactive UC", meta, ignore.case = TRUE)
    ctrl <- grepl("normal (colonic|ileal) mucosa of control", meta, ignore.case = TRUE)
  } else {
    uc <- grepl("ulcerative colitis|\\bUC\\b", meta, ignore.case = TRUE) &
          !grepl("Crohn|non-?involved|non-?inflamed", meta, ignore.case = TRUE)
    ctrl <- grepl("control|normal|healthy", meta, ignore.case = TRUE) &
            !grepl("ulcerative colitis|\\bUC\\b|Crohn", meta, ignore.case = TRUE)
  }
  data.frame(sample_id = rownames(pheno),
             group = ifelse(uc, "UC", ifelse(ctrl, "control", NA_character_)),
             meta = meta, stringsAsFactors = FALSE)
}

process_one <- function(gse) {
  cat("\n=== ", gse, " ===\n")
  x <- read_matrix(gse)
  cat("platform:", x$platform, " samples:", ncol(x$expr), "\n")
  # print a few metadata values to allow manual verification
  for (cc in c("characteristics_ch1", "characteristics_ch1.1", "characteristics_ch1.2",
               "source_name_ch1", "title")) {
    if (!is.null(x$pheno[[cc]])) {
      u <- sort(unique(as.character(x$pheno[[cc]])))
      if (length(u) <= 12) { cat("--", cc, "--\n"); print(u) }
    }
  }
  grp <- classify(gse, x$pheno)
  n_uc <- sum(grp$group == "UC", na.rm = TRUE)
  n_ctrl <- sum(grp$group == "control", na.rm = TRUE)
  cat(sprintf("classified: UC=%d, control=%d (expected %d/%d)\n",
              n_uc, n_ctrl, expected[[gse]]["UC"], expected[[gse]]["control"]))
  if (n_uc != expected[[gse]]["UC"] || n_ctrl != expected[[gse]]["control"]) {
    stop(gse, ": classified counts do not match expected; check metadata above.")
  }
  # keep only selected UC + control samples
  sel <- !is.na(grp$group)
  expr <- x$expr[, sel, drop = FALSE]
  grp <- grp[sel, , drop = FALSE]
  expr <- annotate(gse, expr)
  if (max(expr, na.rm = TRUE) > 100) expr <- log2(expr + 1)
  expr <- sweep(expr, 2, apply(expr, 2, median, na.rm = TRUE), "-")
  med <- apply(expr, 1, median, na.rm = TRUE)
  vr  <- apply(expr, 1, var, na.rm = TRUE)
  # keep genes above the 25th percentile of median expression and variance
  expr <- expr[med >= quantile(med, 0.25, na.rm = TRUE) &
               vr  >= quantile(vr,  0.25, na.rm = TRUE), , drop = FALSE]
  saveRDS(expr, file.path(out_dir, paste0(gse, "_expr.rds")))
  write.csv(expr, file.path(out_dir, paste0(gse, "_expr.csv")))
  write.csv(grp, file.path(out_dir, paste0(gse, "_pheno.csv")), row.names = FALSE)
  cat(sprintf("saved: %d genes x %d samples\n", nrow(expr), ncol(expr)))
}

for (g in names(expected)) {
  res <- tryCatch({ process_one(g); TRUE }, error = function(e) {
    cat("SKIP ", g, ": ", conditionMessage(e), "\n", sep = ""); FALSE
  })
}
cat("\n=== done ===\n")
