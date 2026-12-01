# Run from the public repository root; set PROJECT_ROOT to your local analysis directory.
source("scripts/_config.R")

suppressPackageStartupMessages({ library(Matrix); library(png) })
base <- file.path(PROJECT_ROOT, "02_data/GSE189184")
out_dir <- file.path(PROJECT_ROOT, "05_results/16_spatial")
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

read_sample <- function(sid, disease) {
  d <- file.path(base, sid)
  mat <- readMM(file.path(d, "filtered_feature_bc_matrix", "matrix.mtx.gz"))
  genes <- read.delim(file.path(d, "filtered_feature_bc_matrix", "features.tsv.gz"), header = FALSE)
  bc <- readLines(gzfile(file.path(d, "filtered_feature_bc_matrix", "barcodes.tsv.gz")))
  rownames(mat) <- make.unique(genes$V2); colnames(mat) <- bc
  pos <- read.csv(file.path(d, "spatial", "tissue_positions_list.csv"), header = FALSE,
                  col.names = c("barcode","in_tissue","array_row","array_col","pxl_row","pxl_col"))
  pos <- pos[match(colnames(mat), pos$barcode), ]
  keep <- pos$in_tissue == 1
  mat <- mat[, keep, drop = FALSE]; pos <- pos[keep, ]
  tot <- Matrix::colSums(mat)
  norm <- log1p(t(t(mat) / tot) * 1e4)
  sf <- jsonlite::fromJSON(file.path(d, "spatial", "scalefactors_json.json"))
  img <- png::readPNG(file.path(d, "spatial", "tissue_lowres_image.png"))
  h <- dim(img)[1]; w <- dim(img)[2]; s <- sf$tissue_lowres_scalef
  df <- data.frame(sample = sid, disease = disease, barcode = colnames(mat),
                   x = pos$pxl_col * s, y = h - 1 - pos$pxl_row * s,
                   MTHFD2 = as.numeric(norm["MTHFD2", ]), COX5B = as.numeric(norm["COX5B", ]),
                   stringsAsFactors = FALSE)
  df$score <- as.numeric(scale(df$MTHFD2)) - as.numeric(scale(df$COX5B))
  list(df = df, img = img, w = w, h = h)
}

specs <- list(c("B8","UC"), c("B13","UC"), c("B10","Healthy"), c("C5","Healthy"))
objs <- lapply(specs, function(s) read_sample(s[1], s[2]))
sp <- do.call(rbind, lapply(objs, `[[`, "df"))
write.csv(sp, file.path(out_dir, "GSE189184_spatial_spots.csv"), row.names = FALSE)

summ <- do.call(rbind, lapply(split(sp, sp$sample), function(d) {
  data.frame(sample = d$sample[1], disease = d$disease[1], n_spots = nrow(d),
             MTHFD2_mean = mean(d$MTHFD2), MTHFD2_pct_positive = mean(d$MTHFD2 > 0),
             COX5B_mean = mean(d$COX5B), COX5B_pct_positive = mean(d$COX5B > 0),
             score_mean = mean(d$score))
}))
write.csv(summ, file.path(out_dir, "GSE189184_spatial_summary.csv"), row.names = FALSE)
print(summ)

tests <- data.frame(
  gene = c("MTHFD2","COX5B","score"),
  wilcox_p = c(wilcox.test(MTHFD2 ~ disease, data = sp)$p.value,
               wilcox.test(COX5B ~ disease, data = sp)$p.value,
               wilcox.test(score ~ disease, data = sp)$p.value)
)
write.csv(tests, file.path(out_dir, "GSE189184_spatial_spot_tests.csv"), row.names = FALSE)
print(tests)
