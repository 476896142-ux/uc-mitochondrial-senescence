# Run from the public repository root; set PROJECT_ROOT to your local analysis directory.
source("scripts/_config.R")

# Functional annotation: GO BP, KEGG, STRING for the 10 significant MSR-DEGs
suppressPackageStartupMessages({
  library(clusterProfiler); library(org.Hs.eg.db); library(enrichplot)
})
out_dir <- file.path(PROJECT_ROOT, "05_results/11_functional")
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

msr <- c("CAT","ME2","SLC25A5","NBR1","PINK1","COX5B","MTHFD2","GPX4","UCP2","MAVS")
entrez <- bitr(msr, fromType = "SYMBOL", toType = "ENTREZID", OrgDb = org.Hs.eg.db)

ego <- enrichGO(gene = msr, OrgDb = org.Hs.eg.db, ont = "BP", keyType = "SYMBOL",
                pAdjustMethod = "BH", pvalueCutoff = 1, qvalueCutoff = 1)
write.csv(as.data.frame(ego), file.path(out_dir, "GO_BP_MSR_DEGs.csv"), row.names = FALSE)
cat("GO BP terms:", nrow(as.data.frame(ego)), "\n")
print(head(as.data.frame(ego)[, c("Description","p.adjust","Count")], 10))

ekegg <- tryCatch(
  enrichKEGG(gene = entrez$ENTREZID, organism = "hsa", pvalueCutoff = 1),
  error = function(e) NULL
)
if (!is.null(ekegg)) {
  write.csv(as.data.frame(ekegg), file.path(out_dir, "KEGG_MSR_DEGs.csv"), row.names = FALSE)
  cat("KEGG terms:", nrow(as.data.frame(ekegg)), "\n")
  print(head(as.data.frame(ekegg)[, c("Description","p.adjust","Count")], 10))
}

# STRING network via API
url <- paste0("https://string-db.org/api/tsv/network?identifiers=",
              paste(msr, collapse = "%0d"), "&species=9606&required_score=400")
edges <- tryCatch(read.delim(url, stringsAsFactors = FALSE), error = function(e) NULL)
if (!is.null(edges) && nrow(edges) > 0) {
  write.csv(edges, file.path(out_dir, "STRING_edges.csv"), row.names = FALSE)
  deg <- sort(table(c(edges$preferredName_A, edges$preferredName_B)), decreasing = TRUE)
  cat("STRING edges:", nrow(edges), "\n"); print(deg)
  write.csv(data.frame(gene = names(deg), degree = as.integer(deg)),
            file.path(out_dir, "STRING_degree.csv"), row.names = FALSE)
}
