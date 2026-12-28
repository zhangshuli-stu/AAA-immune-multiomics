#!/usr/bin/env Rscript
# 06c_elasticnet_shap_and_roc_data.R
# Compute exact Linear SHAP for the best-performing ElasticNet model (phi_j(x) = beta_j * (x_j - E[x_j]))
# and save ROC curve coordinates & calibration probabilities across all 4 cohorts.
source("__AAA_ROOT__/AAA_Q1_multiomics/scripts/00_sc_loader.R")
suppressPackageStartupMessages({
  library(glmnet)
  library(pROC)
})

bulk <- readRDS(file.path(PROC, "P3_bulk_cohorts.rds"))
gen_genes <- fread(file.path(RES, "02_AAA_genetic_causal_genes_summary.csv"))
core_immune <- c("GZMK","GZMA","CCL5","CXCL9","CXCL10","STAT1","IRF1","CD8A","CD4","ENTPD1","MS4A1","CXCL13",
                 "SPP1","APOE","LIPA","LPL","IL6R","IL1RN","PLAUR","PLAU","MMP9","MMP12","VCAN","CDKN1A",
                 "ADAMTS8","FBN1","LOXL1","LTBP4","SORT1","NOX4","MYH11")
cand_feats <- unique(c(gen_genes[tier == "Tier1_HighConf_Causal"]$gene_symbol, core_immune))
case_ctrl_cohorts <- c("GSE232911", "GSE57691", "GSE47472", "GSE183464")
shared_ml_genes <- Reduce(intersect, lapply(case_ctrl_cohorts, function(nm) rownames(bulk[[nm]]$E)))
feats <- intersect(cand_feats, shared_ml_genes)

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
cv_enet <- cv.glmnet(tr$X, tr$y, family = "binomial", alpha = 0.5, nfolds = 5, type.measure = "auc")
cf <- as.numeric(coef(cv_enet, s = "lambda.min"))
names(cf) <- rownames(coef(cv_enet, s = "lambda.min"))
nz <- cf[names(cf) != "(Intercept)" & cf != 0]
cat("ElasticNet non-zero features:", length(nz), "\n")

# Exact Linear SHAP in log-odds space across the 95 external samples
X_ext <- rbind(ext1$X, ext2$X, ext3$X)
tr_means <- colMeans(tr$X[, names(nz), drop = FALSE])
shap_ext <- sweep(X_ext[, names(nz), drop = FALSE], 2, tr_means, "-")
shap_ext <- sweep(shap_ext, 2, nz, "*")

enet_shap_sum <- data.table(
  gene = names(nz),
  coef = round(as.numeric(nz), 4),
  mean_abs_shap_ext = round(colMeans(abs(shap_ext)), 4),
  in_Tier1_causal = names(nz) %in% gen_genes[tier == "Tier1_HighConf_Causal"]$gene_symbol,
  is_core_immune  = names(nz) %in% core_immune
)[order(-mean_abs_shap_ext)]
fwrite(enet_shap_sum, file.path(RES, "04_ElasticNet_LinearSHAP_summary.csv"))

enet_shap_long <- rbindlist(lapply(enet_shap_sum$gene[1:min(20, nrow(enet_shap_sum))], function(g) {
  data.table(
    gene = g,
    shap = as.numeric(shap_ext[, g]),
    expr_z = as.numeric(X_ext[, g]),
    cohort = c(rep("GSE57691", nrow(ext1$X)), rep("GSE47472", nrow(ext2$X)), rep("GSE183464", nrow(ext3$X))),
    label  = c(ext1$y, ext2$y, ext3$y)
  )
}))
fwrite(enet_shap_long, file.path(RES, "04_ElasticNet_LinearSHAP_top20_values.csv"))

# Sync ElasticNet rows in 04_ML_external_validation_AUC.csv with this EXACT fitted model (zero discrepancy!)
ml_old <- fread(file.path(RES, "04_ML_external_validation_AUC.csv"))
dsets <- list(Ext_GSE57691 = ext1, Ext_GSE47472 = ext2, Ext_GSE183464 = ext3)
roc_list <- list()
p_pool <- c(); y_pool <- c()
for (dn in names(dsets)) {
  p <- as.numeric(predict(cv_enet, newx = dsets[[dn]]$X, s = "lambda.min", type = "response"))
  p_pool <- c(p_pool, p); y_pool <- c(y_pool, dsets[[dn]]$y)
  rc <- suppressMessages(roc(dsets[[dn]]$y, p, quiet = TRUE))
  ci <- as.numeric(ci.auc(rc, quiet = TRUE))
  ml_old[model == "ElasticNet" & cohort == dn, `:=`(auc = round(as.numeric(auc(rc)), 3), ci_lo = round(ci[1], 3), ci_hi = round(ci[3], 3))]
  roc_list[[dn]] <- data.table(cohort = dn, fpr = 1 - rc$specificities, tpr = rc$sensitivities, auc = round(as.numeric(auc(rc)), 3))
}
rc_pool <- suppressMessages(roc(y_pool, p_pool, quiet = TRUE))
ci_pool <- as.numeric(ci.auc(rc_pool, quiet = TRUE))
ml_old[model == "ElasticNet" & cohort == "Ext_Pooled_3Cohorts", `:=`(auc = round(as.numeric(auc(rc_pool)), 3), ci_lo = round(ci_pool[1], 3), ci_hi = round(ci_pool[3], 3))]
fwrite(ml_old, file.path(RES, "04_ML_external_validation_AUC.csv"))
roc_list[["Ext_Pooled_95"]] <- data.table(cohort = "Ext_Pooled_95", fpr = 1 - rc_pool$specificities, tpr = rc_pool$sensitivities, auc = round(as.numeric(auc(rc_pool)), 3))
fwrite(rbindlist(roc_list), file.path(RES, "04_ElasticNet_ROC_curves.csv"))
print(ml_old[model == "ElasticNet"])

print(enet_shap_sum[1:20])
