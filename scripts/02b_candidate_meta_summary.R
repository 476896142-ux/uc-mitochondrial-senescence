# Run from the public repository root; set PROJECT_ROOT to your local analysis directory.
source("scripts/_config.R")

# Summarize candidate mito-senescence genes against meta-analysis results
meta <- read.csv(file.path(PROJECT_ROOT, "05_results/01_meta/meta_all_genes.csv"), stringsAsFactors = FALSE)
cand <- read.csv(file.path(PROJECT_ROOT, "03_gene_sets/candidate_mito_senescence_genes.csv"), stringsAsFactors = FALSE)$gene
cand <- toupper(trimws(cand))
meta$gene <- toupper(meta$gene)
hit <- meta[meta$gene %in% cand, ]
cat("candidate genes:", length(cand), "\n")
cat("detected in meta universe:", nrow(hit), "\n")
sig <- hit[hit$meta_BH.FDR < 0.05 & abs(hit$meta_logFC) > 0.5, ]
cat("significant MSR-DEGs (FDR<0.05 & |logFC|>0.5):", nrow(sig), "\n")
cat("\n=== MTHFD2 / ME2 ===\n")
print(meta[meta$gene %in% c("MTHFD2","ME2"), c("gene","meta_logFC","meta_P","meta_BH.FDR","I2",
      "GSE75214_logFC","GSE87466_logFC","GSE38713_logFC")])
cat("\n=== significant MSR-DEGs ===\n")
print(sig[order(sig$meta_P), c("gene","meta_logFC","meta_BH.FDR","I2",
      "GSE75214_logFC","GSE87466_logFC","GSE38713_logFC")])
