# Run from the public repository root; set PROJECT_ROOT to your local analysis directory.
source("scripts/_config.R")

suppressPackageStartupMessages(library(pROC))
set.seed(20261201)
base <- PROJECT_ROOT
in_dir <- file.path(base, "02_data/preprocessed_discovery")
cohorts <- c("GSE75214","GSE87466","GSE38713")
genes <- c("MTHFD2","ME2","COX5B")

Xl <- list(); yl <- list(); cl <- list()
for (g in cohorts) {
  e <- readRDS(file.path(in_dir, paste0(g, "_expr.rds")))
  ph <- read.csv(file.path(in_dir, paste0(g, "_pheno.csv")), stringsAsFactors = FALSE)
  ph <- ph[match(colnames(e), ph$sample_id), ]
  sub <- t(scale(t(e[genes, , drop = FALSE])))
  Xl[[g]] <- t(sub); yl[[g]] <- ifelse(ph$group == "UC", 1L, 0L); cl[[g]] <- rep(g, ncol(sub))
}
X <- do.call(rbind, Xl); y <- unlist(yl); coh <- unlist(cl)
dd <- data.frame(y = y, MTHFD2 = X[,1], ME2 = X[,2], COX5B = X[,3], cohort = coh)

fit_me2 <- glm(y ~ MTHFD2 + ME2, data = dd, family = binomial)
fit_cox <- glm(y ~ MTHFD2 + COX5B, data = dd, family = binomial)

auc_of <- function(p, yy) as.numeric(auc(roc(yy, p, quiet = TRUE)))
p_me2 <- predict(fit_me2, type = "response")
p_cox <- predict(fit_cox, type = "response")

# nested bootstrap (200) stratified by cohort and group
strat <- split(seq_along(y), paste(coh, y))
nested <- function(fit, B = 200) {
  app <- auc_of(predict(fit, type = "response"), y)
  opt <- numeric(B)
  for (b in 1:B) {
    idx <- unlist(lapply(strat, function(ix) sample(ix, length(ix), replace = TRUE)))
    fb <- glm(formula(fit), data = dd[idx, ], family = binomial)
    opt[b] <- auc_of(predict(fb, newdata = dd[idx, ], type = "response"), y[idx]) -
              auc_of(predict(fb, newdata = dd, type = "response"), y)
  }
  c(app = app, nested = app - mean(opt), low = quantile(app - opt, 0.025), high = quantile(app - opt, 0.975))
}
n_me2 <- nested(fit_me2); n_cox <- nested(fit_cox)

loco <- function(fit) sapply(cohorts, function(hold) {
  tr <- coh != hold
  fb <- glm(formula(fit), data = dd[tr, ], family = binomial)
  auc_of(predict(fb, newdata = dd[!tr, ], type = "response"), y[!tr])
})
l_me2 <- loco(fit_me2); l_cox <- loco(fit_cox)

# coefficient stability across bootstraps
coef_boot <- function(fit, term) {
  vals <- numeric(200)
  for (b in 1:200) {
    idx <- unlist(lapply(strat, function(ix) sample(ix, length(ix), replace = TRUE)))
    fb <- glm(formula(fit), data = dd[idx, ], family = binomial)
    vals[b] <- coef(fb)[term]
  }
  vals
}
me2_b <- coef_boot(fit_me2, "ME2"); cox_b <- coef_boot(fit_cox, "COX5B")

# external application
s193 <- read.csv(file.path(base, "05_results/07_validation/GSE193677_sample_scores.csv"))
smic <- read.csv(file.path(base, "05_results/07_validation/microarray_scores.csv"))
apply_fit <- function(fit, df) predict(fit, newdata = data.frame(
  MTHFD2 = df$MTHFD2_z, ME2 = df$ME2_z, COX5B = df$COX5B_z), type = "response")

s193$p_me2 <- apply_fit(fit_me2, s193); s193$p_cox <- apply_fit(fit_cox, s193)
smic$p_me2 <- apply_fit(fit_me2, smic); smic$p_cox <- apply_fit(fit_cox, smic)

ext_auc <- function(df, yy, col) {
  if (length(unique(yy)) < 2) return(NA_real_)
  auc_of(df[[col]], yy)
}

rows <- list(); act <- list()
addrow <- function(pair, cohort, nuc, nctrl, aucv) {
  rows[[length(rows)+1]] <<- data.frame(pair = pair, cohort = cohort, n_UC = nuc, n_ctrl = nctrl, AUC = aucv)
}
for (pair in c("MTHFD2+ME2","MTHFD2+COX5B")) {
  col <- if (pair == "MTHFD2+ME2") "p_me2" else "p_cox"
  addrow(pair, "Discovery", sum(y==1), sum(y==0), auc_of(if (pair=="MTHFD2+ME2") p_me2 else p_cox, y))
  for (ds in unique(smic$dataset)) {
    s <- smic[smic$dataset == ds, ]
    addrow(pair, ds, sum(s$y==1), sum(s$y==0), ext_auc(s, s$y, col))
  }
  addrow(pair, "GSE193677", sum(s193$disease=="UC"), sum(s193$disease=="Control"), ext_auc(s193, ifelse(s193$disease=="UC",1L,0L), col))
}

summary_tab <- data.frame(
  pair = c("MTHFD2+ME2","MTHFD2+COX5B"),
  apparent_AUC = c(n_me2["app"], n_cox["app"]),
  nested_AUC = c(n_me2["nested"], n_cox["nested"]),
  nested_low = c(n_me2["low"], n_cox["low"]),
  nested_high = c(n_me2["high"], n_cox["high"]),
  LOCO_min = c(min(l_me2), min(l_cox)),
  LOCO_mean = c(mean(l_me2), mean(l_cox)),
  coef_beta = c(coef(fit_me2)["ME2"], coef(fit_cox)["COX5B"]),
  coef_sign_consistency = c(mean(me2_b < 0), mean(cox_b < 0)),
  coef_median = c(median(me2_b), median(cox_b))
)

# activity-stratified external AUC
s193$y <- ifelse(s193$disease == "UC", 1L, 0L)
act <- rbind(
  data.frame(dataset="GSE193677", comparison="UC inflamed vs control",
             pair="MTHFD2+ME2", AUC=ext_auc(s193[s193$state=="I" | s193$y==0,], 
                                            ifelse(s193$state[s193$state=="I" | s193$y==0]=="I",1L,0L),"p_me2")),
  data.frame(dataset="GSE193677", comparison="UC inflamed vs control",
             pair="MTHFD2+COX5B", AUC=ext_auc(s193[s193$state=="I" | s193$y==0,],
                                             ifelse(s193$state[s193$state=="I" | s193$y==0]=="I",1L,0L),"p_cox")),
  data.frame(dataset="GSE193677", comparison="UC non-inflamed vs control",
             pair="MTHFD2+ME2", AUC=ext_auc(s193[s193$state=="NonI",], s193$y[s193$state=="NonI"],"p_me2")),
  data.frame(dataset="GSE193677", comparison="UC non-inflamed vs control",
             pair="MTHFD2+COX5B", AUC=ext_auc(s193[s193$state=="NonI",], s193$y[s193$state=="NonI"],"p_cox"))
)
s179 <- smic[smic$dataset=="GSE179285",]
for (pair in c("MTHFD2+ME2","MTHFD2+COX5B")) {
  col <- if (pair=="MTHFD2+ME2") "p_me2" else "p_cox"
  for (grp in c("UC inflamed","UC uninflamed")) {
    s <- s179[s179$group %in% c(grp,"Control"),]
    act <- rbind(act, data.frame(dataset="GSE179285", comparison=paste(grp,"vs control"),
                                 pair=pair, AUC=ext_auc(s, s$y, col)))
  }
}

dir.create(file.path(base, "05_results/15_revised_model"), showWarnings = FALSE, recursive = TRUE)
write.csv(summary_tab, file.path(base, "05_results/15_revised_model/revised_model_summary.csv"), row.names = FALSE)
write.csv(do.call(rbind, rows), file.path(base, "05_results/15_revised_model/external_auc_by_pair.csv"), row.names = FALSE)
write.csv(act, file.path(base, "05_results/15_revised_model/activity_dependence.csv"), row.names = FALSE)
write.csv(s193[, c("sample","disease","state","y","p_me2","p_cox")],
          file.path(base, "05_results/15_revised_model/GSE193677_pair_scores.csv"), row.names = FALSE)
write.csv(smic[, c("dataset","sample","y","group","p_me2","p_cox")],
          file.path(base, "05_results/15_revised_model/microarray_pair_scores.csv"), row.names = FALSE)
print(summary_tab); print(do.call(rbind, rows)); print(act)
