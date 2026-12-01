# Input preparation retained from the original analysis; plot and file-writing blocks omitted.
suppressPackageStartupMessages({ library(GEOquery) })

load_gpl_annot <- function(gz_path) {
  lines <- readLines(gzfile(gz_path), warn = FALSE)
  hdr <- which(grepl("^ID\t", lines) & grepl("Gene symbol", lines))[1]
  tab <- read.delim(text = paste(lines[hdr:length(lines)], collapse = "\n"),
                    header = TRUE, sep = "\t", quote = "", comment.char = "",
                    check.names = FALSE, colClasses = "character")
  data.frame(ID = tab[["ID"]], symbol = tab[["Gene symbol"]], stringsAsFactors = FALSE)
}
symbol_expr <- function(expr, map) {
  s <- toupper(trimws(map$symbol[match(rownames(expr), map$ID)]))
  keep <- !is.na(s) & s != ""
  expr <- expr[keep, , drop = FALSE]; s <- s[keep]
  avg <- rowMeans(expr, na.rm = TRUE); ord <- order(s, -avg)
  expr <- expr[ord, , drop = FALSE]; s <- s[ord]
  first <- !duplicated(s); expr <- expr[first, , drop = FALSE]; rownames(expr) <- s[first]
  expr
}

## Figure 7a: GSE38713 tissue states
x <- getGEO(filename = file.path(root,"02_data/series_matrix/GSE38713_series_matrix.txt.gz"), getGPL = FALSE)
if (length(x) > 1) x <- x[[1]]
meta <- apply(pData(x), 1, paste, collapse = " | ")
grp <- ifelse(grepl("remission", meta), "Rem",
       ifelse(grepl("active disease \\(involved mucosa\\)", meta), "Inv",
       ifelse(grepl("active disease \\(non-involved mucosa\\)", meta), "Non-inv", "Ctrl")))
suppressPackageStartupMessages(library(hgu133plus2.db))
sym <- AnnotationDbi::mapIds(hgu133plus2.db, keys = rownames(exprs(x)), column = "SYMBOL",
                             keytype = "PROBEID", multiVals = "first")
e <- symbol_expr(exprs(x), data.frame(ID = names(sym), symbol = as.character(sym)))
e <- sweep(e, 2, apply(e, 2, median, na.rm = TRUE), "-")
d7a <- data.frame(gene = rep(c("MTHFD2","ME2"), each = length(grp)),
                  group = rep(grp, 2),
                  value = c(e["MTHFD2", ], e["ME2", ]))
d7a$group <- factor(d7a$group, levels = c("Ctrl","Rem","Non-inv","Inv"))
d7a$gene <- factor(d7a$gene, levels = c("MTHFD2","ME2"))

x2 <- getGEO(filename = file.path(root,"02_data/GSE179285/GSE179285_series_matrix.txt.gz"), getGPL = FALSE)
if (length(x2) > 1) x2 <- x2[[1]]
meta2 <- apply(pData(x2), 1, paste, collapse = " | ")
keep <- grepl("tissue: Colon", meta2)
g2 <- ifelse(grepl("diagnosis: Ulcerative colitis", meta2) & grepl("inflammation: Inflamed", meta2), "UC infl.",
      ifelse(grepl("diagnosis: Ulcerative colitis", meta2) & grepl("inflammation: Uninflamed", meta2), "UC uninfl.",
      ifelse(grepl("diagnosis: Healthy control", meta2), "Ctrl", NA)))
keep <- keep & !is.na(g2)
i2 <- load_gpl_annot(file.path(root,"02_data/GPL/GPL6480.annot.gz"))
e2 <- symbol_expr(exprs(x2)[, keep, drop = FALSE], i2)
e2 <- sweep(e2, 2, apply(e2, 2, median, na.rm = TRUE), "-")
d7b <- data.frame(gene = rep(c("MTHFD2","ME2"), each = sum(keep)),
                  group = rep(g2[keep], 2),
                  value = c(e2["MTHFD2", ], e2["ME2", ]))
d7b$group <- factor(d7b$group, levels = c("Ctrl","UC uninfl.","UC infl."))
d7b$gene <- factor(d7b$gene, levels = c("MTHFD2","ME2"))
