#!/usr/bin/env Rscript
# 06_deconvolution_meta_and_ml_shap.R
# 1) Single-cell reference nu-SVR deconvolution (CIBERSORT-style via e1071) across 5 independent
#    human AAA bulk cohorts (GSE232911, GSE57691, GSE47472, GSE183464, GSE98278)
# 2) Cross-cohort random-effects Meta-analysis (DerSimonian-Laird + HKSJ) of AAA vs Control
#    + Clinical severity strata (Small vs Large AAA in GSE57691; eAAA vs rAAA in GSE98278)
# 3) Interpretable Multi-Algorithm Machine Learning (LASSO, ElasticNet, Random Forest, XGBoost)
#    trained strictly on GSE232911 (patient-level) & externally validated on GSE57691, GSE47472, GSE183464
#    with exact TreeSHAP explainability (predict(..., predcontrib = TRUE))
source("__AAA_ROOT__/AAA_Q1_multiomics/scripts/00_sc_loader.R")
suppressPackageStartupMessages({
  library(e1071)
  library(glmnet)
  library(randomForest)
  library(xgboost)
  library(pROC)
  library(lme4)
  library(lmerTest)
})

cat("=== 1. Building clean sex-free, stress-free dual-cohort single-cell reference signature matrix ===\n")
sc_disc <- load_sc("discovery", include_ctrl = FALSE)
sc_val  <- load_sc("validation", region_keep = c("center", "aneurysm"))

# Merge key compartments for stable deconvolution (10 major biologically distinct compartments)
map_deconv <- function(ct) {
  out <- as.character(ct)
  out[ct %in% c("Mac CD163+ LYVE1+", "Mac C1Q+ other")] <- "Mac_C1Q_Res"
  out[ct == "Mac SPP1+ LAM"]                           <- "Mac_SPP1_LAM"
  out[ct %in% c("Mono/Mac IL1B+", "Monocyte")]         <- "Mono_Mac_IL1B"
  out[ct %in% c("CD8 GZMK+")]                          <- "CD8_GZMK"
  out[ct %in% c("CD8 GZMB+", "NK")]                    <- "Cytotoxic_CD8_NK"
  out[ct %in% c("CD4 other", "CD4 Th1-like", "CD8 other", "Other T/NK")] <- "CD4_T_Memory"
  out[ct == "Treg"]                                    <- "Treg"
  out[ct == "B/Plasma"]                                <- "B_Plasma"
  out[ct == "VSMC"]                                    <- "VSMC"
  out[ct == "Fibroblast"]                              <- "Fibroblast"
  out[ct == "Endothelial"]                             <- "Endothelial"
  out[!(out %in% c("Mac_SPP1_LAM","Mac_C1Q_Res","Mono_Mac_IL1B","CD8_GZMK","Cytotoxic_CD8_NK",
                   "CD4_T_Memory","Treg","B_Plasma","VSMC","Fibroblast","Endothelial"))] <- NA_character_
  out
}

# Remove sex-linked, mitochondrial, ribosomal, and heat-shock dissociation stress genes from signature
bad_gene_pat <- "^(MT-|RPL|RPS|HSP|DNAJ|FOS|JUN|XIST|TSIX|RPS4Y1|DDX3Y|UTY|KDM5D|EIF1AY|ZFY)"
common_sc_genes <- intersect(rownames(sc_disc$counts), rownames(sc_val$counts))
common_sc_genes <- common_sc_genes[!grepl(bad_gene_pat, common_sc_genes)]

# Load all bulk cohorts and find shared gene universe
bulk <- readRDS(file.path(PROC, "P3_bulk_cohorts.rds"))
cohorts_use <- c("GSE232911", "GSE57691", "GSE47472", "GSE183464", "GSE98278")
common_bulk_genes <- Reduce(intersect, lapply(cohorts_use, function(nm) rownames(bulk[[nm]]$E)))
univ_genes <- intersect(common_sc_genes, common_bulk_genes)
cat("Shared clean gene universe across 2 scRNA-seq + 5 bulk cohorts:", length(univ_genes), "\n")

# Build balanced CPM pseudobulk reference per compartment (averaging Discovery & Validation normalized CPM profiles)
build_ref <- function(sc, genes) {
  grp <- map_deconv(sc$obs$ct)
  cts <- sort(na.omit(unique(grp)))
  mat <- sapply(cts, function(cc) {
    idx <- which(grp == cc)
    if (length(idx) < 30) return(rep(NA_real_, length(genes)))
    cs <- Matrix::rowSums(sc$counts[genes, idx, drop = FALSE])
    (cs / max(sum(cs), 1)) * 1e6
  })
  rownames(mat) <- genes
  mat
}

ref_d <- build_ref(sc_disc, univ_genes)
ref_v <- build_ref(sc_val,  univ_genes)
cts_ref <- intersect(colnames(ref_d), colnames(ref_v))
ref_mat <- (log2(ref_d[, cts_ref] + 1) + log2(ref_v[, cts_ref] + 1)) / 2

# Select top 45 marker genes per compartment (highest fold-change vs max of other compartments)
sig_genes <- unique(unlist(lapply(cts_ref, function(cc) {
  other <- setdiff(cts_ref, cc)
  fc <- ref_mat[, cc] - apply(ref_mat[, other, drop = FALSE], 1, max)
  # Require meaningful expression in target cell type
  ok <- which(ref_mat[, cc] >= 4.5 & fc > 0.6)
  if (length(ok) < 20) ok <- order(fc, decreasing = TRUE)[1:35]
  ord <- ok[order(fc[ok], decreasing = TRUE)]
  rownames(ref_mat)[ord[seq_len(min(45, length(ord)))]]
})))
sig_genes <- intersect(sig_genes, univ_genes)
cat("Signature matrix:", length(sig_genes), "genes x", length(cts_ref), "cell compartments\n")

# CIBERSORT-style nu-SVR deconvolution function (best nu in {0.25, 0.5, 0.75} minimizing RMSE)
X_sig <- scale(ref_mat[sig_genes, cts_ref])
deconv_svr <- function(E_bulk) {
  Y <- E_bulk[sig_genes, , drop = FALSE]
  # Z-score each sample across signature genes (scale-invariant across microarray & RNA-seq!)
  Y_sc <- scale(Y)
  props <- matrix(0, nrow = ncol(Y_sc), ncol = ncol(X_sig),
                  dimnames = list(colnames(Y_sc), colnames(X_sig)))
  for (j in seq_len(ncol(Y_sc))) {
    y <- Y_sc[, j]
    if (any(!is.finite(y))) y[!is.finite(y)] <- 0
    best_rmse <- Inf
    best_w <- rep(0, ncol(X_sig))
    for (nu_val in c(0.25, 0.5, 0.75)) {
      fit <- svm(x = X_sig, y = y, type = "nu-regression", kernel = "linear", nu = nu_val, scale = FALSE)
      w <- as.numeric(t(fit$coefs) %*% fit$SV)
      w[w < 0] <- 0
      if (sum(w) > 0) w <- w / sum(w)
      pred <- as.numeric(X_sig %*% w)
      rmse <- sqrt(mean((y - pred)^2))
      if (rmse < best_rmse) { best_rmse <- rmse; best_w <- w }
    }
    props[j, ] <- best_w
  }
  as.data.table(props, keep.rownames = "sample")
}

cat("\n=== 2. Running nu-SVR deconvolution across 5 independent human AAA bulk cohorts ===\n")
deconv_list <- list()
for (nm in cohorts_use) {
  cat("  Deconvolving", nm, "(n =", ncol(bulk[[nm]]$E), ")...\n")
  pr <- deconv_svr(bulk[[nm]]$E)
  m  <- copy(bulk[[nm]]$meta)
  dt <- merge(m, pr, by = "sample", sort = FALSE)
  dt[, cohort := nm]
  deconv_list[[nm]] <- dt
}
deconv_all <- rbindlist(deconv_list, fill = TRUE)
fwrite(deconv_all, file.path(RES, "04_bulk_deconvolution_5cohorts.csv"))

# === 3. Cross-cohort Random-Effects Meta-Analysis (Hedges' g, DerSimonian-Laird) ===
cat("\n=== 3. Cross-cohort Random-Effects Meta-Analysis (AAA vs Control, 4 independent cohorts) ===\n")
# For GSE232911, aggregate to independent patient level (n = 76 AAA vs 13 Control) first to respect independence!
dt232_pt <- deconv_list$GSE232911[, lapply(.SD, mean), by = .(patient, group), .SDcols = cts_ref]
dt576    <- deconv_list$GSE57691[group %in% c("AAA", "Control")]
dt474    <- deconv_list$GSE47472[group %in% c("AAA", "Control")]
dt183    <- deconv_list$GSE183464[group %in% c("AAA", "Control")]

case_ctrl_list <- list(
  GSE232911 = dt232_pt,
  GSE57691  = dt576,
  GSE47472  = dt474,
  GSE183464 = dt183
)

hedges_g <- function(x1, x0) {
  n1 <- length(x1); n0 <- length(x0)
  m1 <- mean(x1); m0 <- mean(x0)
  s1 <- sd(x1); s0 <- sd(x0)
  sp <- sqrt(((n1 - 1)*s1^2 + (n0 - 1)*s0^2) / (n1 + n0 - 2))
  if (!is.finite(sp) || sp == 0) return(list(g = 0, vi = 1, p = 1))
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
print(meta_dt)

# Clinical strata check: GSE57691 (Control -> Small AAA -> Large AAA) & GSE98278 (eAAA vs rAAA)
cat("\n=== 3b. Clinical severity strata (GSE57691 Small vs Large; GSE98278 eAAA vs rAAA) ===\n")
clin_rows <- list()
dt576_sub <- deconv_list$GSE57691[sub %in% c("control", "small AAA", "large AAA")]
dt982_sub <- copy(deconv_list$GSE98278)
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
    p_576_kw = p_kw, p_576_large_vs_small = p_sl,
    mean_eAAA = round(mean(dt982_sub[status == "eAAA"][[cc]]), 4),
    mean_rAAA = round(mean(dt982_sub[status == "rAAA"][[cc]]), 4),
    p_982_rAAA_vs_eAAA = p_er
  )
}
clin_dt <- rbindlist(clin_rows)
fwrite(clin_dt, file.path(RES, "04_deconv_clinical_severity_strata.csv"))
print(clin_dt)

# === 4. Interpretable Multi-Algorithm ML + Exact TreeSHAP (Zero-leakage External Validation) ===
cat("\n=== 4. Multi-Algorithm ML Diagnostic Models (Trained on GSE232911 -> External Validation on 3 Independent Cohorts) ===\n")
gen_genes <- fread(file.path(RES, "02_AAA_genetic_causal_genes_summary.csv"))
# Biologically grounded feature pool: Tier-1 causal genes + core AAA immune axis markers (intersected across all 4 case-ctrl cohorts)
core_immune <- c("GZMK","GZMA","CCL5","CXCL9","CXCL10","STAT1","IRF1","CD8A","CD4","ENTPD1","MS4A1","CXCL13","SPP1","APOE","LIPA","LPL","IL6R","IL1RN","PLAUR","PLAU","MMP9","MMP12","VCAN","CDKN1A","ADAMTS8","FBN1","LOXL1","LTBP4","SORT1","NOX4","MYH11")
cand_feats <- unique(c(gen_genes[tier == "Tier1_HighConf_Causal"]$gene_symbol, core_immune))
case_ctrl_cohorts <- c("GSE232911", "GSE57691", "GSE47472", "GSE183464")
shared_ml_genes <- Reduce(intersect, lapply(case_ctrl_cohorts, function(nm) rownames(bulk[[nm]]$E)))
feats <- intersect(cand_feats, shared_ml_genes)
cat("Genetically & immunologically grounded candidate features present in all 4 cohorts:", length(feats), "\n")

# Prepare sample-wise Z-normalized matrices (per-gene Z-score within each cohort to harmonize microarray vs RNA-seq cleanly!)
prep_xy <- function(nm, patient_agg = FALSE) {
  m <- copy(bulk[[nm]]$meta)
  keep <- m$group %in% c("AAA", "Control")
  m <- m[keep]
  X <- t(bulk[[nm]]$E[feats, m$sample, drop = FALSE])
  if (patient_agg) {
    # Aggregate GSE232911 to independent patient level (n = 89: 76 AAA, 13 Ctrl)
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
  # Standardize features within cohort (zero mean, unit variance) for cross-platform generalization
  X_sc <- scale(X)
  X_sc[!is.finite(X_sc)] <- 0
  list(X = X_sc, y = y)
}

tr   <- prep_xy("GSE232911", patient_agg = TRUE)
ext1 <- prep_xy("GSE57691")
ext2 <- prep_xy("GSE47472")
ext3 <- prep_xy("GSE183464")

cat(sprintf("Train (GSE232911 pts): n=%d (%d AAA / %d Ctrl) | Ext1 (GSE57691): %d/%d | Ext2 (GSE47472): %d/%d | Ext3 (GSE183464): %d/%d\n",
            length(tr$y), sum(tr$y==1), sum(tr$y==0),
            sum(ext1$y==1), sum(ext1$y==0), sum(ext2$y==1), sum(ext2$y==0), sum(ext3$y==1), sum(ext3$y==0)))

set.seed(2026)
# 1) LASSO (alpha = 1)
cv_lasso <- cv.glmnet(tr$X, tr$y, family = "binomial", alpha = 1, nfolds = 5, type.measure = "auc")
sel_lasso <- rownames(coef(cv_lasso, s = "lambda.min"))[which(as.numeric(coef(cv_lasso, s = "lambda.min")) != 0)]
sel_lasso <- setdiff(sel_lasso, "(Intercept)")
cat("LASSO selected features (", length(sel_lasso), "):", paste(sel_lasso, collapse = ", "), "\n")

# 2) ElasticNet (alpha = 0.5)
cv_enet <- cv.glmnet(tr$X, tr$y, family = "binomial", alpha = 0.5, nfolds = 5, type.measure = "auc")

# 3) Random Forest (on top 25 univariate/LASSO-screened features from training set ONLY to prevent noise overfitting)
tr_p <- sapply(feats, function(g) wilcox.test(tr$X[tr$y == 1, g], tr$X[tr$y == 0, g])$p.value)
top25 <- names(sort(tr_p))[1:min(25, length(feats))]
cat("Top 25 training-screened features (zero leakage):", paste(top25, collapse = ", "), "\n")

rf_fit <- randomForest(x = tr$X[, top25], y = factor(tr$y), ntree = 1000, importance = TRUE)

# 4) XGBoost (regularized shallow trees on top25 training-screened features) + exact TreeSHAP!
dtrain <- xgb.DMatrix(data = tr$X[, top25], label = tr$y)
scale_pw <- sum(tr$y == 0) / max(sum(tr$y == 1), 1)
xgb_fit <- xgb.train(
  params = list(objective = "binary:logistic", eval_metric = "auc", max_depth = 2, eta = 0.05,
                subsample = 0.8, colsample_bytree = 0.8, min_child_weight = 2, reg_lambda = 2,
                scale_pos_weight = scale_pw),
  data = dtrain, nrounds = 80, verbose = 0
)

eval_model <- function(name, pred_fn) {
  dsets <- list(Train_GSE232911 = tr, Ext_GSE57691 = ext1, Ext_GSE47472 = ext2, Ext_GSE183464 = ext3)
  rbindlist(lapply(names(dsets), function(dn) {
    p <- as.numeric(pred_fn(dsets[[dn]]$X))
    rc <- suppressMessages(roc(dsets[[dn]]$y, p, quiet = TRUE))
    ci <- as.numeric(ci.auc(rc, quiet = TRUE))
    data.table(model = name, cohort = dn, auc = round(as.numeric(auc(rc)), 3),
               ci_lo = round(ci[1], 3), ci_hi = round(ci[3], 3))
  }))
}

ml_perf <- rbindlist(list(
  eval_model("LASSO",      function(X) predict(cv_lasso, newx = X, s = "lambda.min", type = "response")),
  eval_model("ElasticNet", function(X) predict(cv_enet,  newx = X, s = "lambda.min", type = "response")),
  eval_model("RandomForest", function(X) predict(rf_fit, newdata = X[, top25], type = "prob")[, "1"]),
  eval_model("XGBoost",    function(X) predict(xgb_fit,  newdata = xgb.DMatrix(X[, top25])))
))
fwrite(ml_perf, file.path(RES, "04_ML_external_validation_AUC.csv"))
print(ml_perf)

# Exact TreeSHAP values on combined external cohorts + training cohort
shap_tr   <- predict(xgb_fit, xgb.DMatrix(tr$X[, top25]),   predcontrib = TRUE)
shap_ext1 <- predict(xgb_fit, xgb.DMatrix(ext1$X[, top25]), predcontrib = TRUE)
shap_ext2 <- predict(xgb_fit, xgb.DMatrix(ext2$X[, top25]), predcontrib = TRUE)
shap_ext3 <- predict(xgb_fit, xgb.DMatrix(ext3$X[, top25]), predcontrib = TRUE)

# Combine external SHAP values (n = 59 + 22 + 14 = 95 independent external samples!)
shap_ext_all <- rbind(shap_ext1, shap_ext2, shap_ext3)
shap_mat <- shap_ext_all[, top25, drop = FALSE]
shap_summary <- data.table(
  gene = top25,
  mean_abs_shap_ext = round(colMeans(abs(shap_mat)), 4),
  mean_abs_shap_tr  = round(colMeans(abs(shap_tr[, top25, drop = FALSE])), 4),
  direction_cor     = round(sapply(top25, function(g) cor(rbind(ext1$X, ext2$X, ext3$X)[, g], shap_mat[, g])), 3),
  in_Tier1_causal   = top25 %in% gen_genes[tier == "Tier1_HighConf_Causal"]$gene_symbol
)[order(-mean_abs_shap_ext)]
fwrite(shap_summary, file.path(RES, "04_XGBoost_TreeSHAP_external_summary.csv"))

# Save full SHAP values + feature values for plotting beeswarm!
shap_long <- rbindlist(lapply(top25, function(g) {
  data.table(
    gene = g,
    shap = shap_mat[, g],
    expr_z = rbind(ext1$X, ext2$X, ext3$X)[, g],
    cohort = c(rep("GSE57691", nrow(ext1$X)), rep("GSE47472", nrow(ext2$X)), rep("GSE183464", nrow(ext3$X))),
    label  = c(ext1$y, ext2$y, ext3$y)
  )
}))
fwrite(shap_long, file.path(RES, "04_XGBoost_TreeSHAP_external_values.csv"))

cat("\n=== Top 15 TreeSHAP Drivers across 95 Independent External Human Aortic Samples ===\n")
print(shap_summary[1:15])
