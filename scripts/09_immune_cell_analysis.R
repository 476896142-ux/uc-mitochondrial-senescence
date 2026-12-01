# Run from the public repository root; set PROJECT_ROOT to your local analysis directory.
source("scripts/_config.R")

# GSE125527 single-cell: MTHFD2/ME2 localization + patient-level immune composition
suppressPackageStartupMessages({ library(data.table); library(Matrix); library(pROC) })
set.seed(20261130)
dir_in <- file.path(PROJECT_ROOT, "02_data/GSE125527")
out_dir <- file.path(PROJECT_ROOT, "05_results/09_singlecell")
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

meta <- fread(file.path(dir_in, "GSE125527_cell_metadata.csv.gz"))
genes <- fread(file.path(dir_in, "GSE125527_gene_id_rownames.csv.gz"), header = FALSE)[[1]]
cells <- fread(file.path(dir_in, "GSE125527_cell_id_colnames.csv.gz"), header = FALSE)[[1]]
cat("cells:", length(cells), "genes:", length(genes), "\n")
cat("tissue:\n"); print(table(meta$tissue_assignment))
cat("disease:\n"); print(table(meta$disease_assignment))
cat("celltype:\n"); print(table(meta$celltype))

# sparse triplets (row=gene index, col=cell index)
tri <- fread(file.path(dir_in, "GSE125527_UMI_cell_table_sparse.csv.gz"))
cat("triplets:", nrow(tri), "\n")
mat <- sparseMatrix(i = tri$row, j = tri$col, x = tri$value,
                    dims = c(length(genes), length(cells)), giveCsparse = TRUE)
rownames(mat) <- genes
colnames(mat) <- cells
rm(tri); gc()

# per-cell normalize: CPM-like 1e4 + log1p
tot <- Matrix::colSums(mat)
norm <- mat
norm@x <- log1p(norm@x / rep(tot, diff(norm@p)) * 1e4)

idx <- match(meta$cell_id, colnames(norm))
ok <- !is.na(idx)
meta <- meta[ok]; idx <- idx[ok]

genes_use <- intersect(c("MTHFD2","ME2"), rownames(norm))
expr <- as.matrix(norm[genes_use, idx, drop = FALSE])

# rectosigmoid/rectum only if tissue labels distinguish (use all tissues otherwise)
if (any(grepl("^R", meta$tissue_assignment))) {
  keep <- grepl("^R", meta$tissue_assignment)
  cat("using rectum cells:", sum(keep), "\n")
} else { keep <- rep(TRUE, nrow(meta)) }

# celltype x disease mean expression
ct_dis <- paste(meta$celltype[keep], meta$disease_assignment[keep], sep = " | ")
res <- do.call(rbind, lapply(genes_use, function(g) {
  vals <- expr[g, keep]
  agg <- tapply(vals, ct_dis, mean)
  data.frame(gene = g, group = names(agg), mean_expr = as.numeric(agg), stringsAsFactors = FALSE)
}))
write.csv(res, file.path(out_dir, "GSE125527_gene_by_celltype_disease.csv"), row.names = FALSE)

# patient-level composition
comp <- as.data.frame.matrix(table(paste(meta$patient_assignment[keep], meta$disease_assignment[keep], sep = "|"),
                                   meta$celltype[keep]))
props <- comp / rowSums(comp)
props$key <- rownames(props)
write.csv(props, file.path(out_dir, "GSE125527_patient_composition.csv"), row.names = FALSE)

# Mann-Whitney per celltype (UC vs healthy), BH
key_split <- strsplit(rownames(props), "\\|")
disease <- sapply(key_split, `[`, 2)
case_label <- if ("diseased" %in% disease) "diseased" else "UC"
pvals <- sapply(setdiff(colnames(props), "key"), function(ct) {
  wilcox.test(props[disease == case_label, ct], props[disease == "healthy", ct], exact = FALSE)$p.value
})
comp_res <- data.frame(celltype = names(pvals), p = pvals, FDR = p.adjust(pvals, "BH"))
write.csv(comp_res, file.path(out_dir, "GSE125527_composition_tests.csv"), row.names = FALSE)
cat("\ncomposition tests:\n"); print(comp_res)
