# Run from the public repository root; set PROJECT_ROOT to your local analysis directory.
source("scripts/_config.R")

# Count candidate genes detectable in the annotated platform universe,
# before expression/variance filtering (outline defines "detectable" at >=3 cohorts).
suppressPackageStartupMessages({ library(GEOquery) })
cand <- toupper(trimws(read.csv(file.path(PROJECT_ROOT, "03_gene_sets/candidate_mito_senescence_genes.csv"))$gene))
matrix_dir <- file.path(PROJECT_ROOT, "02_data/series_matrix")
gpl_dir <- file.path(PROJECT_ROOT, "02_data/GPL")

load_gpl_annot <- function(gz_path) {
  lines <- readLines(gzfile(gz_path), warn = FALSE)
  hdr <- which(grepl("^ID\t", lines) & grepl("Gene symbol", lines))[1]
  tab <- read.delim(text = paste(lines[hdr:length(lines)], collapse = "\n"),
                    header = TRUE, sep = "\t", quote = "", comment.char = "",
                    check.names = FALSE, colClasses = "character")
  data.frame(ID = tab[["ID"]], symbol = tab[["Gene symbol"]], stringsAsFactors = FALSE)
}

symbols_for <- function(gse) {
  x <- getGEO(filename = file.path(matrix_dir, paste0(gse, "_series_matrix.txt.gz")), getGPL = FALSE)
  if (length(x) > 1) x <- x[[1]]
  ids <- rownames(exprs(x))
  if (gse == "GSE38713") {
    suppressPackageStartupMessages(library(hgu133plus2.db))
    s <- AnnotationDbi::mapIds(hgu133plus2.db, keys = ids, column = "SYMBOL", keytype = "PROBEID", multiVals = "first")
    toupper(trimws(as.character(s)))
  } else if (gse == "GSE87466") {
    m <- load_gpl_annot(file.path(gpl_dir, "GPL13158.annot.gz"))
    toupper(trimws(m$symbol[match(ids, m$ID)]))
  } else {
    db <- getExportedValue("hugene10sttranscriptcluster.db", "hugene10sttranscriptcluster.db")
    s <- AnnotationDbi::mapIds(db, keys = ids, column = "SYMBOL", keytype = "PROBEID", multiVals = "first")
    toupper(trimws(as.character(s)))
  }
}

sets <- lapply(c("GSE75214","GSE87466","GSE38713"), function(g) {
  s <- symbols_for(g); s <- s[!is.na(s) & s != ""]
  cat(g, "candidates present:", sum(cand %in% s), "\n")
  s
})
common <- Reduce(intersect, sets)
cat("candidates detectable in all 3 cohorts (before filter):", sum(cand %in% common), "\n")
