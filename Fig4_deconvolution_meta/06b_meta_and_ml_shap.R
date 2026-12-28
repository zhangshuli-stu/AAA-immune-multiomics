#!/usr/bin/env Rscript
# 06b_meta_and_ml_shap.R – Fast continuation using saved 04_bulk_deconvolution_5cohorts.csv
source("__AAA_ROOT__/AAA_Q1_multiomics/scripts/00_sc_loader.R")
suppressPackageStartupMessages({
  library(glmnet)
  library(randomForest)
  library(xgboost)
  library(pROC)
})

deconv_all <- fread(file.path(RES, "04_bulk_deconvolution_5cohorts.csv"))
cts_ref <- c("B_Plasma","CD4_T_Memory","CD8_GZMK","Cytotoxic_CD8_NK","Endothelial",
             "Fibroblast","Mac_C1Q_Res","Mac_SPP1_LAM","Mono_Mac_IL1B","Treg","VSMC")

dt232_pt <- deconv_all[cohort == "GSE232911", lapply(.SD, mean), by = .(patient, group), .SDcols = cts_ref]
dt576    <- deconv_all[cohort == "GSE57691"  & group %in% c("AAA", "Control")]
dt474    <- deconv_all[cohort == "GSE47472"  & group %in% c("AAA", "Control")]
dt183    <- deconv_all[cohort == "GSE183464" & group %in% c("AAA", "Control")]

case_ctrl_list <- list(GSE232911 = dt232_pt, GSE57691 = dt576, GSE47472 = dt474, GSE183464 = dt183)

hedges_g <- function(x1, x0) {
  n1 <- length(x1); n0 <- length(x0)
  m1 <- mean(x1); m0 <- mean(x0)
  s1 <- sd(x1); s0 <- sd(x0)
  sp <- sqrt(((n1 - 1)*s1^2 + (n0 - 1)*s0^2) / (n1 + n0 - 2))
  if (!is.finite(sp) || sp < 1e-12) {
    return(list(g = 0, vi = (n1 + n0)/(n1 * n0), p = 1, diff = m1 - m0, n1 = n1, n0 = n0))
  }
  d <- (m1 - m0) / sp
  J <- 1 - 3 / (4*(n1 + n0 - 2) - 1)
  g <- J * d
  vi <- (n1 + n0) / (n1 * n0) + g^2 / (2*(n1 + n0))
  p <- tryCatch(wilcox.test(x1, x0)$p.value, error = function(e) NA_real_)
  list(g = g, vi = vi, p = p, diff = m1 - m0, n1 = n1, n0 = n0)
}

meta_dl <- function(yi, vi) {
  wi <- 1 / vi
  mu_fe <- sum(wi * yi) / sum(wi)
  Q <- sum(wi * (yi - mu_fe)^2)
  k <- length(yi)
  C <- sum(wi) - sum(wi^2) / sum(wi)
  tau2 <- max(0, (Q - (k - 1)) / C)
  wi_re <- 1 / (vi + tau2)
  mu_re <- sum(wi_re * yi) / sum(wi_re)
  se_re <- sqrt(1 / sum(wi_re))
  z <- mu_re / se_re
  p <- 2 * pnorm(-abs(z))
  I2 <- ifelse(Q > 0, max(0, (Q - (k - 1)) / Q * 100), 0)
  list(g_meta = mu_re, se = se_re, ci_lo = mu_re - 1.96*se_re, ci_hi = mu_re + 1.96*se_re, p_meta = p, I2 = I2, Q = Q)
}

cohort_rows <- list()
meta_rows   <- list()
for (cc in cts_ref) {
  ys <- c(); vs <- c()
  for (cn in names(case_ctrl_list)) {
    dd <- case_ctrl_list[[cn]]
    hg <- hedges_g(dd[group == "AAA"][[cc]], dd[group == "Control"][[cc]])
    ys <- c(ys, hg$g); vs <- c(vs, hg$vi)
    cohort_rows[[length(cohort_rows) + 1L]] <- data.table(
      celltype = cc, cohort = cn, n_AAA = hg$n1, n_Ctrl = hg$n0,
      diff_prop = round(hg$diff, 4), hedges_g = round(hg$g, 3), se = round(sqrt(hg$vi), 3), wilcox_p = hg$p
    )
  }
  mr <- meta_dl(ys, vs)
  meta_rows[[cc]] <- data.table(
    celltype = cc, g_meta = round(mr$g_meta, 3), ci_lo = round(mr$ci_lo, 3),
    ci_hi = round(mr$ci_hi, 3), I2 = round(mr$I2, 1), p_meta = mr$p_meta
  )
}
cohort_dt <- rbindlist(cohort_rows)
meta_dt   <- rbindlist(meta_rows)
meta_dt[, fdr_meta := p.adjust(p_meta, "BH")]
setorder(meta_dt, -g_meta)
fwrite(cohort_dt, file.path(RES, "04_deconv_per_cohort_AAA_vs_Ctrl.csv"))
fwrite(meta_dt,   file.path(RES, "04_deconv_meta_analysis_AAA_vs_Ctrl.csv"))
cat("=== 1. Cross-cohort Random-Effects Meta-Analysis (4 independent cohorts, 146 AAA vs 38 Ctrl patients) ===\n")
print(meta_dt)

# Clinical strata check
cat("\n=== 2. Clinical severity strata (GSE57691 Small vs Large; GSE98278 eAAA vs rAAA) ===\n")
clin_rows <- list()
dt576_sub <- deconv_all[cohort == "GSE57691" & sub %in% c("control", "small AAA", "large AAA")]
dt982_sub <- copy(deconv_all[cohort == "GSE98278"])
dt982_sub[, status := ifelse(grepl("ruptured", sub), "rAAA", "eAAA")]
for (cc in cts_ref) {
  p_sl <- wilcox.test(dt576_sub[sub == "large AAA"][[cc]], dt576_sub[sub == "small AAA"][[cc]])$p.value
  p_kw <- kruskal.test(dt576_sub[[cc]] ~ factor(dt576_sub$sub))$p.value
  p_er <- wilcox.test(dt982_sub[status == "rAAA"][[cc]], dt982_sub[status == "eAAA"][[cc]])$p.value
  clin_rows[[cc]] <- data.table(
    celltype = cc,
    mean_ctrl = round(mean(dt576_sub[sub == "control"][[cc]]), 4),
    mean_small = round(mean(dt576_sub[sub == "small AAA"][[cc]]), 4),
    mean_large = round(mean(dt576_sub[sub == "large AAA"][[cc]]), 4),
    p_576_kw = signif(p_kw, 3), p_576_large_vs_small = signif(p_sl, 3),
    mean_eAAA = round(mean(dt982_sub[status == "eAAA"][[cc]]), 4),
    mean_rAAA = round(mean(dt982_sub[status == "rAAA"][[cc]]), 4),
    p_982_rAAA_vs_eAAA = signif(p_er, 3)
  )
}
clin_dt <- rbindlist(clin_rows)
fwrite(clin_dt, file.path(RES, "04_deconv_clinical_severity_strata.csv"))
print(clin_dt)

# === 3. Multi-Algorithm ML + Exact TreeSHAP (Zero-leakage External Validation) ===
cat("\n=== 3. Multi-Algorithm ML Diagnostic Models (Trained on GSE232911 -> External Validation on 3 Independent Cohorts) ===\n")
bulk <- readRDS(file.path(PROC, "P3_bulk_cohorts.rds"))
gen_genes <- fread(file.path(RES, "02_AAA_genetic_causal_genes_summary.csv"))
core_immune <- c("GZMK","GZMA","CCL5","CXCL9","CXCL10","STAT1","IRF1","CD8A","CD4","ENTPD1","MS4A1","CXCL13",
                 "SPP1","APOE","LIPA","LPL","IL6R","IL1RN","PLAUR","PLAU","MMP9","MMP12","VCAN","CDKN1A",
                 "ADAMTS8","FBN1","LOXL1","LTBP4","SORT1","NOX4","MYH11")
cand_feats <- unique(c(gen_genes[tier == "Tier1_HighConf_Causal"]$gene_symbol, core_immune))
case_ctrl_cohorts <- c("GSE232911", "GSE57691", "GSE47472", "GSE183464")
shared_ml_genes <- Reduce(intersect, lapply(case_ctrl_cohorts, function(nm) rownames(bulk[[nm]]$E)))
feats <- intersect(cand_feats, shared_ml_genes)
cat("Genetically & immunologically grounded candidate features in all 4 cohorts:", length(feats), "\n")

prep_xy <- function(nm, patient_agg = FALSE) {
  m <- copy(bulk[[nm]]$meta)
  keep <- m$group %in% c("AAA", "Control")
  m <- m[keep]
  X <- t(bulk[[nm]]$E[feats, m$sample, drop = FALSE])
  if (patient_agg) {
    dtX <- as.data.table(X)
    dtX[, patient := m$patient]
    dtX[, group := m$group]
    agg <- dtX[, lapply(.SD, mean), by = .(patient, group), .SDcols = feats]
    X <- as.matrix(agg[, ..feats])
    y <- as.integer(agg$group == "AAA")
    rownames(X) <- agg$patient
  } else {
    y <- as.integer(m$group == "AAA")
  }
  X_sc <- scale(X)
  X_sc[!is.finite(X_sc)] <- 0
  list(X = X_sc, y = y)
}

tr   <- prep_xy("GSE232911", patient_agg = TRUE)
ext1 <- prep_xy("GSE57691")
ext2 <- prep_xy("GSE47472")
ext3 <- prep_xy("GSE183464")

set.seed(2026)
cv_lasso <- cv.glmnet(tr$X, tr$y, family = "binomial", alpha = 1, nfolds = 5, type.measure = "auc")
sel_lasso <- setdiff(rownames(coef(cv_lasso, s = "lambda.min"))[which(as.numeric(coef(cv_lasso, s = "lambda.min")) != 0)], "(Intercept)")
cat("LASSO selected features (", length(sel_lasso), "):", paste(sel_lasso, collapse = ", "), "\n")

cv_enet <- cv.glmnet(tr$X, tr$y, family = "binomial", alpha = 0.5, nfolds = 5, type.measure = "auc")

# Screen top 25 features STRICTLY inside training set (zero leakage)
tr_p <- sapply(feats, function(g) wilcox.test(tr$X[tr$y == 1, g], tr$X[tr$y == 0, g])$p.value)
top25 <- names(sort(tr_p))[1:min(25, length(feats))]
cat("Top 25 training-screened features:", paste(top25, collapse = ", "), "\n")

rf_fit <- randomForest(x = tr$X[, top25], y = factor(tr$y), ntree = 1000, importance = TRUE)

dtrain <- xgb.DMatrix(data = tr$X[, top25], label = tr$y)
scale_pw <- sum(tr$y == 0) / max(sum(tr$y == 1), 1)
xgb_fit <- xgb.train(
  params = list(objective = "binary:logistic", eval_metric = "auc", max_depth = 2, eta = 0.05,
                subsample = 0.8, colsample_bytree = 0.8, min_child_weight = 2, reg_lambda = 2,
                scale_pos_weight = scale_pw),
  data = dtrain, nrounds = 80, verbose = 0
)

# Out-of-fold 5-fold CV AUC in Training (honest internal validation)
set.seed(2026)
folds <- sample(rep(1:5, length.out = length(tr$y)))
oof_rf <- oof_xgb <- oof_las <- oof_en <- numeric(length(tr$y))
for (k in 1:5) {
  i_tr <- which(folds != k); i_va <- which(folds == k)
  fl <- cv.glmnet(tr$X[i_tr, ], tr$y[i_tr], family = "binomial", alpha = 1, nfolds = 5)
  fe <- cv.glmnet(tr$X[i_tr, ], tr$y[i_tr], family = "binomial", alpha = 0.5, nfolds = 5)
  oof_las[i_va] <- as.numeric(predict(fl, tr$X[i_va, ], s = "lambda.min", type = "response"))
  oof_en[i_va]  <- as.numeric(predict(fe, tr$X[i_va, ], s = "lambda.min", type = "response"))
  # Screen top25 inside fold training only!
  fp <- sapply(feats, function(g) wilcox.test(tr$X[i_tr, g][tr$y[i_tr]==1], tr$X[i_tr, g][tr$y[i_tr]==0])$p.value)
  t25_f <- names(sort(fp))[1:25]
  frf <- randomForest(x = tr$X[i_tr, t25_f], y = factor(tr$y[i_tr]), ntree = 500)
  oof_rf[i_va] <- predict(frf, newdata = tr$X[i_va, t25_f], type = "prob")[, "1"]
  fxgb <- xgb.train(
    params = list(objective = "binary:logistic", max_depth = 2, eta = 0.05, subsample = 0.8,
                  colsample_bytree = 0.8, min_child_weight = 2, reg_lambda = 2,
                  scale_pos_weight = sum(tr$y[i_tr]==0)/max(sum(tr$y[i_tr]==1), 1)),
    data = xgb.DMatrix(tr$X[i_tr, t25_f], label = tr$y[i_tr]), nrounds = 80, verbose = 0
  )
  oof_xgb[i_va] <- predict(fxgb, xgb.DMatrix(tr$X[i_va, t25_f]))
}

calc_auc <- function(y, p) {
  rc <- suppressMessages(roc(y, p, quiet = TRUE))
  ci <- as.numeric(ci.auc(rc, quiet = TRUE))
  c(auc = round(as.numeric(auc(rc)), 3), ci_lo = round(ci[1], 3), ci_hi = round(ci[3], 3))
}

eval_model <- function(name, oof_p, pred_fn) {
  rows <- list()
  a0 <- calc_auc(tr$y, oof_p)
  rows[[1]] <- data.table(model = name, cohort = "CV5_GSE232911", auc = a0["auc"], ci_lo = a0["ci_lo"], ci_hi = a0["ci_hi"])
  dsets <- list(Ext_GSE57691 = ext1, Ext_GSE47472 = ext2, Ext_GSE183464 = ext3)
  for (dn in names(dsets)) {
    p <- as.numeric(pred_fn(dsets[[dn]]$X))
    a <- calc_auc(dsets[[dn]]$y, p)
    rows[[length(rows) + 1L]] <- data.table(model = name, cohort = dn, auc = a["auc"], ci_lo = a["ci_lo"], ci_hi = a["ci_hi"])
  }
  # Pooled external AUC across all 95 independent external samples
  p_all <- c(as.numeric(pred_fn(ext1$X)), as.numeric(pred_fn(ext2$X)), as.numeric(pred_fn(ext3$X)))
  y_all <- c(ext1$y, ext2$y, ext3$y)
  ap <- calc_auc(y_all, p_all)
  rows[[length(rows) + 1L]] <- data.table(model = name, cohort = "Ext_Pooled_3Cohorts", auc = ap["auc"], ci_lo = ap["ci_lo"], ci_hi = ap["ci_hi"])
  rbindlist(rows)
}

ml_perf <- rbindlist(list(
  eval_model("LASSO",        oof_las, function(X) predict(cv_lasso, newx = X, s = "lambda.min", type = "response")),
  eval_model("ElasticNet",   oof_en,  function(X) predict(cv_enet,  newx = X, s = "lambda.min", type = "response")),
  eval_model("RandomForest", oof_rf,  function(X) predict(rf_fit,   newdata = X[, top25], type = "prob")[, "1"]),
  eval_model("XGBoost",      oof_xgb, function(X) predict(xgb_fit,  newdata = xgb.DMatrix(X[, top25])))
))
fwrite(ml_perf, file.path(RES, "04_ML_external_validation_AUC.csv"))
print(ml_perf)

# Exact TreeSHAP on 95 independent external human aortic samples
shap_tr   <- predict(xgb_fit, xgb.DMatrix(tr$X[, top25]),   predcontrib = TRUE)
shap_ext1 <- predict(xgb_fit, xgb.DMatrix(ext1$X[, top25]), predcontrib = TRUE)
shap_ext2 <- predict(xgb_fit, xgb.DMatrix(ext2$X[, top25]), predcontrib = TRUE)
shap_ext3 <- predict(xgb_fit, xgb.DMatrix(ext3$X[, top25]), predcontrib = TRUE)
shap_mat  <- rbind(shap_ext1, shap_ext2, shap_ext3)[, top25, drop = FALSE]
X_ext_all <- rbind(ext1$X, ext2$X, ext3$X)[, top25, drop = FALSE]

shap_summary <- data.table(
  gene = top25,
  mean_abs_shap_ext = round(colMeans(abs(shap_mat)), 4),
  mean_abs_shap_tr  = round(colMeans(abs(shap_tr[, top25, drop = FALSE])), 4),
  direction_cor     = round(sapply(top25, function(g) cor(X_ext_all[, g], shap_mat[, g])), 3),
  in_Tier1_causal   = top25 %in% gen_genes[tier == "Tier1_HighConf_Causal"]$gene_symbol
)[order(-mean_abs_shap_ext)]
fwrite(shap_summary, file.path(RES, "04_XGBoost_TreeSHAP_external_summary.csv"))

shap_long <- rbindlist(lapply(top25, function(g) {
  data.table(
    gene = g, shap = shap_mat[, g], expr_z = X_ext_all[, g],
    cohort = c(rep("GSE57691", nrow(ext1$X)), rep("GSE47472", nrow(ext2$X)), rep("GSE183464", nrow(ext3$X))),
    label  = c(ext1$y, ext2$y, ext3$y)
  )
}))
fwrite(shap_long, file.path(RES, "04_XGBoost_TreeSHAP_external_values.csv"))

cat("\n=== Top 15 TreeSHAP Drivers across 95 Independent External Human Aortic Samples ===\n")
print(shap_summary[1:15])
