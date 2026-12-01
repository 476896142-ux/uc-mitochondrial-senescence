# Run from the public repository root; set PROJECT_ROOT to your local analysis directory.
source("scripts/_config.R")

suppressPackageStartupMessages(library(pROC))
base <- PROJECT_ROOT; in_dir <- file.path(base, "02_data/preprocessed_discovery")
cohorts <- c("GSE75214","GSE87466","GSE38713")
Xl <- list(); yl <- list()
for (g in cohorts) {
  e <- readRDS(file.path(in_dir, paste0(g, "_expr.rds")))
  ph <- read.csv(file.path(in_dir, paste0(g, "_pheno.csv"))); ph <- ph[match(colnames(e), ph$sample_id), ]
  s <- t(scale(t(e[c("MTHFD2","ME2","COX5B"), , drop = FALSE])))
  Xl[[g]] <- t(s); yl[[g]] <- ifelse(ph$group=="UC",1L,0L)
}
X <- do.call(rbind, Xl); y <- unlist(yl)
dd <- data.frame(y=y, MTHFD2=X[,1], ME2=X[,2], COX5B=X[,3])
fit <- glm(y ~ MTHFD2 + COX5B, data=dd, family=binomial)

s193 <- read.csv(file.path(base, "05_results/07_validation/GSE193677_sample_scores.csv"))
smic <- read.csv(file.path(base, "05_results/07_validation/microarray_scores.csv"))
prob <- function(df) predict(fit, newdata=data.frame(MTHFD2=df$MTHFD2_z, ME2=df$ME2_z, COX5B=df$COX5B_z), type="response")
s193$p <- prob(s193); smic$p <- prob(smic)
s193$y <- ifelse(s193$disease=="UC",1L,0L)

rows <- list()
add <- function(ds, yy, pp, nuc, nc) {
  r <- roc(yy, pp, quiet=TRUE); ci <- as.numeric(ci.auc(r))
  br <- mean((pp-yy)^2)
  cal <- glm(yy ~ qlogis(pmin(pmax(pp,1e-6),1-1e-6)), family=binomial)
  rows[[length(rows)+1]] <<- data.frame(dataset=ds, n_UC=nuc, n_ctrl=nc, AUC=as.numeric(auc(r)),
                                        CI_low=ci[1], CI_high=ci[3], Brier=br, cal_slope=as.numeric(coef(cal)[2]))
}
add("GSE193677", s193$y, s193$p, sum(s193$y==1), sum(s193$y==0))
for (ds in unique(smic$dataset)) { s <- smic[smic$dataset==ds,]; add(ds, s$y, s$p, sum(s$y==1), sum(s$y==0)) }
out <- do.call(rbind, rows)
write.csv(out, file.path(base, "05_results/15_revised_model/cox5b_external_metrics.csv"), row.names=FALSE)
print(out)
