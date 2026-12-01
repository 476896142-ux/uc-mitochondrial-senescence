# Run from the public repository root; set PROJECT_ROOT to your local analysis directory.
source("scripts/_config.R")

# UMAP for GSE125527 rectum cells (B/M/DC/NK/T/unknown)
suppressPackageStartupMessages({
  library(data.table); library(Matrix); library(irlba); library(uwot)
})
set.seed(20261201)
dir_in <- file.path(PROJECT_ROOT, "02_data/GSE125527")
out_file <- file.path(PROJECT_ROOT, "05_results/09_singlecell/GSE125527_rectum_umap.csv")

meta <- fread(file.path(dir_in, "GSE125527_cell_metadata.csv.gz"))
genes <- fread(file.path(dir_in, "GSE125527_gene_id_rownames.csv.gz"), header = FALSE)[[1]]
cells <- fread(file.path(dir_in, "GSE125527_cell_id_colnames.csv.gz"), header = FALSE)[[1]]
tri <- fread(file.path(dir_in, "GSE125527_UMI_cell_table_sparse.csv.gz"))
mat <- sparseMatrix(i = tri$row, j = tri$col, x = tri$value,
                    dims = c(length(genes), length(cells)), giveCsparse = TRUE)
rownames(mat) <- genes; colnames(mat) <- cells
rm(tri); gc()

idx <- match(meta$cell_id, colnames(mat))
ok <- !is.na(idx)
meta <- meta[ok]; idx <- idx[ok]
keep <- grepl("^R", meta$tissue_assignment)
meta <- meta[keep]; idx <- idx[keep]
mat <- mat[, idx, drop = FALSE]
cat("rectum cells:", ncol(mat), " genes:", nrow(mat), "\n")

tot <- Matrix::colSums(mat)
mat@x <- log1p(mat@x / rep(tot, diff(mat@p)) * 1e4)
mu <- Matrix::rowMeans(mat)
mu2 <- Matrix::rowMeans(mat^2)
v <- mu2 - mu^2
top <- order(v, decreasing = TRUE)[1:2000]

pca <- prcomp_irlba(t(mat[top, , drop = FALSE]), n = 30, center = TRUE, scale. = FALSE)
cat("PCA done\n")
um <- uwot::umap(pca$x[, 1:20], n_neighbors = 30, min_dist = 0.3,
                 metric = "cosine", verbose = TRUE)
res <- data.frame(cell_id = meta$cell_id, UMAP1 = um[,1], UMAP2 = um[,2],
                  celltype = meta$celltype, disease = meta$disease_assignment,
                  patient = meta$patient_assignment, stringsAsFactors = FALSE)
fwrite(res, out_file)
cat("saved", out_file, "\n")
