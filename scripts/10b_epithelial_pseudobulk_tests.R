# Run from the public repository root; set PROJECT_ROOT to your local analysis directory.
source("scripts/_config.R")

d <- read.csv(file.path(PROJECT_ROOT, "05_results/09_singlecell/GSE116222_pseudobulk.csv"))
for (g in c("MTHFD2","ME2")) {
  x <- d[d$gene == g, ]
  kt <- kruskal.test(log2CPM ~ condition, data = x)
  cat(g, ": Kruskal-Wallis p =", signif(kt$p.value,4), "\n")
  print(aggregate(log2CPM ~ condition, data = x, FUN = mean))
}
