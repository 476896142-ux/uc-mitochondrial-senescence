source("scripts/_config.R")
folders <- c("02_data/series_matrix", "02_data/GPL", "02_data/preprocessed_discovery",
             "02_data/GSE193677", "02_data/GSE179285", "02_data/GSE16879",
             "02_data/GSE125527", "02_data/GSE116222", "02_data/GSE189184",
             "03_gene_sets", "05_results/04_model", "05_results/09_singlecell")
for (f in folders) dir.create(file.path(PROJECT_ROOT, f), recursive = TRUE, showWarnings = FALSE)
for (f in list.files("gene_sets", pattern = "\\.csv$", full.names = TRUE)) {
  target <- file.path(PROJECT_ROOT, "03_gene_sets", basename(f))
  if (file.exists(target)) {
    message("Kept existing gene set: ", target)
  } else {
    stopifnot(file.copy(f, target, overwrite = FALSE))
  }
}
message("Local folders and gene-set snapshots prepared. Download source data separately; see INPUTS.csv.")
