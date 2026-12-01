# Input preparation retained from the original analysis; plot and file-writing blocks omitted.
suppressPackageStartupMessages({ library(pROC); library(igraph) })
suppressPackageStartupMessages(library(ggrepel))

go <- read.csv(file.path(root,"05_results/11_functional/GO_BP_MSR_DEGs.csv"), stringsAsFactors = FALSE)
kegg <- read.csv(file.path(root,"05_results/11_functional/KEGG_MSR_DEGs.csv"), stringsAsFactors = FALSE)
parse_ratio <- function(x) sapply(strsplit(x, "/"), function(v) as.numeric(v[1]) / as.numeric(v[2]))
go$ratio <- parse_ratio(go$GeneRatio); kegg$ratio <- parse_ratio(kegg$GeneRatio)

edges <- read.csv(file.path(root,"05_results/11_functional/STRING_edges.csv"), stringsAsFactors = FALSE)

s1 <- read.csv(file.path(root,"05_results/15_revised_model/GSE193677_pair_scores.csv"))
s2 <- read.csv(file.path(root,"05_results/15_revised_model/microarray_pair_scores.csv"))
scores <- rbind(
  data.frame(dataset = "GSE193677", y = s1$y, prob = s1$p_cox),
  data.frame(dataset = s2$dataset, y = s2$y, prob = s2$p_cox)
)
sets <- c("GSE193677","GSE179285","GSE16879")

roc_df <- do.call(rbind, lapply(sets, function(d) {
  x <- scores[scores$dataset == d, ]
  r <- roc(x$y, x$prob, quiet = TRUE)
  data.frame(dataset = d, fpr = 1 - r$specificities, tpr = r$sensitivities)
}))

cal_df <- do.call(rbind, lapply(sets, function(d) {
  x <- scores[scores$dataset == d, ]
  br <- unique(quantile(x$prob, seq(0, 1, 0.2), na.rm = TRUE))
  x$bin <- cut(x$prob, br, include.lowest = TRUE)
  agg <- aggregate(cbind(y, prob) ~ bin, data = x, FUN = mean)
  data.frame(dataset = d, predicted = agg$prob, observed = agg$y)
}))

thr <- seq(0.01, 0.99, by = 0.01)
dc_df <- do.call(rbind, lapply(sets, function(d) {
  x <- scores[scores$dataset == d, ]
  prev <- mean(x$y)
  nb <- sapply(thr, function(t) {
    pos <- x$prob >= t
    tp <- sum(pos & x$y == 1) / nrow(x)
    fp <- sum(pos & x$y == 0) / nrow(x)
    tp - fp * t / (1 - t)
  })
  data.frame(dataset = d, threshold = thr, net_benefit = nb)
}))

auc_df <- do.call(rbind, lapply(sets, function(d) {
  x <- scores[scores$dataset == d, ]
  r <- roc(x$y, x$prob, quiet = TRUE); ci <- as.numeric(ci.auc(r))
  data.frame(dataset = d, AUC = as.numeric(auc(r)), low = ci[1], high = ci[3])
}))
auc_df$dataset <- factor(auc_df$dataset, levels = rev(sets))
