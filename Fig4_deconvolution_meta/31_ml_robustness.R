#!/usr/bin/env Rscript
# 31_ml_robustness.R — reviewer checks for the AAA classifier (Fig. 5)
#   1) repeated nested 5-fold CV in GSE232911 with scaling and feature screening inside each training fold (50 repeats)
#   2) sensitivity of external AUC to the normalization: within-cohort z (Fig. 5), training-set mean/SD, within-sample ranks
#   3) benchmarks: random gene sets (expression matched), Tier-1 only, immune only, deconvolved cell fractions, VSMC fraction, CXCL10
#   4) calibration, sensitivity/specificity at thresholds fixed in training, PR-AUC
# External metrics are written for two cohort sets: "all3" (as in Fig. 5) and "no47472" (GSE47472 removed).
# The models are those of scripts 06b/06c (same data, features, seeds, hyper-parameters); trained on GSE232911 only.
suppressPackageStartupMessages({ library(data.table); library(glmnet); library(randomForest); library(xgboost); library(pROC); library(parallel) })
t0 <- Sys.time()
PROJ <- "__AAA_ROOT__"
RES  <- file.path(PROJ, "AAA_Q1_multiomics/results"); NC <- max(1, detectCores() - 1)
bulk <- readRDS(file.path(PROJ, "reanalysis_GZMK/data/processed/P3_bulk_cohorts.rds"))
gen  <- fread(file.path(RES, "02_AAA_genetic_causal_genes_summary.csv")); T1 <- gen[tier == "Tier1_HighConf_Causal"]$gene_symbol
core_immune <- c("GZMK","GZMA","CCL5","CXCL9","CXCL10","STAT1","IRF1","CD8A","CD4","ENTPD1","MS4A1","CXCL13","SPP1","APOE","LIPA","LPL","IL6R","IL1RN","PLAUR","PLAU",
                 "MMP9","MMP12","VCAN","CDKN1A","ADAMTS8","FBN1","LOXL1","LTBP4","SORT1","NOX4","MYH11")
COH <- c("GSE232911", "GSE57691", "GSE47472", "GSE183464"); EXT <- COH[-1]
SETS <- list(all3 = EXT, no47472 = setdiff(EXT, "GSE47472"))
shared <- Reduce(intersect, lapply(COH, function(n) rownames(bulk[[n]]$E)))
feats  <- intersect(unique(c(T1, core_immune)), shared); cat("features:", length(feats), " shared genes:", length(shared), "\n")

raw_xy <- function(nm, genes, rank = FALSE) {                    # unscaled; GSE232911 averaged per individual
  m <- copy(bulk[[nm]]$meta); m <- m[group %in% c("AAA", "Control")]
  E <- bulk[[nm]]$E[shared, m$sample, drop = FALSE]
  if (rank) E <- apply(E, 2, function(v) rank(v) / length(v))
  X <- t(E[genes, , drop = FALSE])
  if (nm == "GSE232911") {
    a <- as.data.table(X)[, `:=`(patient = m$patient, group = m$group)][, lapply(.SD, mean), by = .(patient, group), .SDcols = genes]
    X <- as.matrix(a[, ..genes]); y <- as.integer(a$group == "AAA"); rownames(X) <- a$patient
  } else y <- as.integer(m$group == "AAA")
  list(X = X, y = y)
}
zfit <- function(X) list(m = colMeans(X), s = apply(X, 2, sd))
zapp <- function(X, z) { r <- sweep(sweep(X, 2, z$m), 2, z$s, "/"); r[!is.finite(r)] <- 0; r }
zself <- function(X) zapp(X, zfit(X))
aucci <- function(y, p) { r <- roc(y, p, quiet = TRUE, direction = "<", levels = 0:1); ci <- as.numeric(ci.auc(r)); c(auc = ci[2], lo = ci[1], hi = ci[3]) }
xpar <- function(y) list(objective = "binary:logistic", eval_metric = "auc", max_depth = 2, eta = 0.05, subsample = 0.8, colsample_bytree = 0.8,
                         min_child_weight = 2, reg_lambda = 2, scale_pos_weight = sum(y == 0) / max(sum(y == 1), 1), nthread = 1)
top25 <- function(X, y) { p <- suppressWarnings(apply(X, 2, function(v) wilcox.test(v[y == 1], v[y == 0])$p.value)); names(sort(p))[1:25] }
fit4 <- function(X, y, ntree = 1000) {
  l <- cv.glmnet(X, y, family = "binomial", alpha = 1, nfolds = 5, type.measure = "auc"); e <- cv.glmnet(X, y, family = "binomial", alpha = 0.5, nfolds = 5, type.measure = "auc")
  t25 <- top25(X, y); rf <- randomForest(x = X[, t25], y = factor(y), ntree = ntree)
  xg <- xgb.train(params = xpar(y), data = xgb.DMatrix(X[, t25], label = y), nrounds = 80, verbose = 0)
  list(LASSO = function(N) as.numeric(predict(l, N, s = "lambda.min", type = "response")), ElasticNet = function(N) as.numeric(predict(e, N, s = "lambda.min", type = "response")),
       RandomForest = function(N) as.numeric(predict(rf, N[, t25], type = "prob")[, "1"]), XGBoost = function(N) as.numeric(predict(xg, xgb.DMatrix(N[, t25]))),
       .sel = { b <- as.matrix(coef(e, s = "lambda.min"))[-1, 1]; names(b)[b != 0] })
}
MOD <- c("ElasticNet", "LASSO", "RandomForest", "XGBoost")
D <- lapply(setNames(COH, COH), raw_xy, genes = feats); tr <- D$GSE232911; Ztr <- zself(tr$X); y <- tr$y
pub <- fread(file.path(RES, "04_ML_external_validation_AUC.csv"))

# ---- 0. published models, refitted with the published seeds ----
set.seed(2026); en <- cv.glmnet(Ztr, y, family = "binomial", alpha = 0.5, nfolds = 5, type.measure = "auc")            # script 06c
set.seed(2026); la <- cv.glmnet(Ztr, y, family = "binomial", alpha = 1, nfolds = 5, type.measure = "auc"); invisible(cv.glmnet(Ztr, y, family = "binomial", alpha = 0.5, nfolds = 5, type.measure = "auc"))
t25 <- top25(Ztr, y); rf <- randomForest(x = Ztr[, t25], y = factor(y), ntree = 1000, importance = TRUE)
pm <- xpar(y); pm$nthread <- NULL; xg <- xgb.train(params = pm, data = xgb.DMatrix(Ztr[, t25], label = y), nrounds = 80, verbose = 0)
PF <- list(ElasticNet = function(N) as.numeric(predict(en, N, s = "lambda.min", type = "response")), LASSO = function(N) as.numeric(predict(la, N, s = "lambda.min", type = "response")),
           RandomForest = function(N) as.numeric(predict(rf, N[, t25], type = "prob")[, "1"]), XGBoost = function(N) as.numeric(predict(xg, xgb.DMatrix(N[, t25]))))
cf <- as.matrix(coef(en, s = "lambda.min"))[, 1]
old <- fread(file.path(RES, "04_ElasticNet_LinearSHAP_summary.csv"))
cat("elastic net: non-zero", sum(cf[-1] != 0), "; max |coef - published|", max(abs(round(cf[old$gene], 4) - old$coef)), "\n")
PX <- rbindlist(lapply(EXT, function(n) rbindlist(lapply(MOD, function(m) data.table(model = m, cohort = n, id = seq_along(D[[n]]$y), y = D[[n]]$y, p = PF[[m]](zself(D[[n]]$X)))))))
ea <- PX[, as.list(aucci(y, p)), by = .(model, cohort)]
ea <- merge(ea, pub[, .(model, cohort = sub("Ext_", "", cohort), pub = auc)], by = c("model", "cohort")); ea[, d := round(auc, 3) - pub]
print(ea); fwrite(PX, file.path(RES, "31_ML_external_predictions.csv"))

# ---- 1. repeated nested CV ----
RP <- 50
one <- function(r) {
  set.seed(31000 + r); f <- integer(length(y)); for (k in 0:1) f[y == k] <- sample(rep(sample(5), length.out = sum(y == k)))
  P <- matrix(NA_real_, length(y), 4, dimnames = list(NULL, MOD)); S <- list()
  for (k in 1:5) { i <- f != k; z <- zfit(tr$X[i, ]); m <- fit4(zapp(tr$X[i, ], z), y[i], ntree = 500); N <- zapp(tr$X[!i, , drop = FALSE], z)
    for (a in MOD) P[!i, a] <- m[[a]](N); S[[k]] <- m$.sel }
  list(P = P, S = S)
}
cv <- mclapply(1:RP, one, mc.cores = NC); stopifnot(!any(vapply(cv, inherits, TRUE, "try-error")))
cvr <- rbindlist(lapply(1:RP, function(r) rbindlist(lapply(MOD, function(a) data.table(rep = r, model = a, t(aucci(y, cv[[r]]$P[, a])))))))
cvs <- cvr[, .(auc = mean(auc), ci_lo = mean(lo), ci_hi = mean(hi), min_rep = min(auc), max_rep = max(auc), sd_rep = sd(auc)), by = model]
fwrite(cvr, file.path(RES, "31_ML_nestedCV_repeats.csv")); fwrite(cvs, file.path(RES, "31_ML_nestedCV_summary.csv")); cat("\nnested CV\n"); print(cvs)
sel <- as.data.table(table(gene = unlist(lapply(cv, `[[`, "S"))))[, freq := N / (RP * 5)][order(-freq)][, `:=`(tier1 = gene %in% T1, in_final = gene %in% old$gene)]
fwrite(sel, file.path(RES, "31_ML_selection_frequency.csv"))

# ---- 2. normalization ----
R <- lapply(setNames(COH, COH), raw_xy, genes = feats, rank = TRUE)
ztr <- zfit(tr$X); zr <- zfit(R$GSE232911$X); set.seed(2026); fr <- fit4(zapp(R$GSE232911$X, zr), y)
NP <- rbindlist(lapply(EXT, function(n) rbindlist(lapply(MOD, function(m) rbind(
  data.table(norm = "within_cohort_z", p = PF[[m]](zself(D[[n]]$X))), data.table(norm = "training_params", p = PF[[m]](zapp(D[[n]]$X, ztr))),
  data.table(norm = "sample_rank", p = fr[[m]](zapp(R[[n]]$X, zr))))[, `:=`(model = m, cohort = n, y = rep(D[[n]]$y, 3))]))))
nr <- rbind(NP[, as.list(aucci(y, p)), by = .(norm, model, cohort)],
            rbindlist(lapply(names(SETS), function(s) NP[cohort %in% SETS[[s]], as.list(aucci(y, p)), by = .(norm, model)][, cohort := paste0("Pooled_", s)])), use.names = TRUE)
fwrite(nr, file.path(RES, "31_ML_normalization.csv")); cat("\nnormalization, elastic net\n"); print(dcast(nr[model == "ElasticNet"], norm ~ cohort, value.var = "auc"))

# ---- 3. benchmarks (elastic net, same pipeline and seed) ----
dc <- fread(file.path(RES, "04_bulk_deconvolution_5cohorts.csv")); CT <- c("B_Plasma","CD4_T_Memory","CD8_GZMK","Cytotoxic_CD8_NK","Endothelial","Fibroblast","Mac_C1Q_Res","Mac_SPP1_LAM","Mono_Mac_IL1B","Treg","VSMC")
frac <- function(n) { d <- dc[cohort == n & group %in% c("AAA", "Control")]
  if (n == "GSE232911") { a <- d[, lapply(.SD, mean), by = patient, .SDcols = CT]; X <- as.matrix(a[match(rownames(tr$X), patient), ..CT]) } else X <- as.matrix(d[match(bulk[[n]]$meta[group %in% c("AAA","Control")]$sample, sample), ..CT])
  stopifnot(nrow(X) == length(D[[n]]$y), !anyNA(X)); X }
FX <- lapply(setNames(COH, COH), frac); ALL <- lapply(setNames(COH, COH), raw_xy, genes = shared)
en_ext <- function(L, seed = 2026) { set.seed(seed); m <- cv.glmnet(zself(L$GSE232911), y, family = "binomial", alpha = 0.5, nfolds = 5, type.measure = "auc")
  list(p = lapply(setNames(EXT, EXT), function(n) as.numeric(predict(m, zself(L[[n]]), s = "lambda.min"))), k = sum(as.matrix(coef(m, s = "lambda.min"))[-1, 1] != 0)) }
sub <- function(g) lapply(ALL, function(d) d$X[, g, drop = FALSE])
GS <- list(Full = feats, Tier1 = intersect(feats, T1), Immune = setdiff(intersect(feats, core_immune), T1))
B <- lapply(GS, function(g) en_ext(sub(g))); B$Fractions <- en_ext(FX)
one_feature <- function(L, sgn) list(p = lapply(setNames(EXT, EXT), function(n) sgn * as.numeric(zself(L[[n]]))), k = 1)
B$VSMC <- one_feature(lapply(FX, function(x) x[, "VSMC", drop = FALSE]), -1); B$CXCL10 <- one_feature(sub("CXCL10"), 1)
nf <- c(sapply(GS, length), Fractions = 11, VSMC = 1, CXCL10 = 1); Y <- lapply(D, `[[`, "y")
ev <- function(P, co) aucci(unlist(Y[co]), unlist(P[co]))
bm <- rbindlist(lapply(names(B), function(b) rbindlist(lapply(c(as.list(EXT), SETS), function(co) data.table(set = b, n_features = nf[[b]], n_nonzero = B[[b]]$k,
        cohort = if (length(co) == 1) co else paste0("Pooled_", names(SETS)[vapply(SETS, identical, TRUE, co)]), t(ev(B[[b]]$p, co)))))))
# paired DeLong against the full model
dl <- rbindlist(lapply(names(SETS), function(s) rbindlist(lapply(setdiff(names(B), "Full"), function(b) { yy <- unlist(Y[SETS[[s]]])
  q <- roc.test(roc(yy, unlist(B$Full$p[SETS[[s]]]), quiet = TRUE, direction = "<", levels = 0:1), roc(yy, unlist(B[[b]]$p[SETS[[s]]]), quiet = TRUE, direction = "<", levels = 0:1), method = "delong", paired = TRUE)
  data.table(set = b, cohort = paste0("Pooled_", s), delong_p_vs_full = q$p.value) }))))
bm <- merge(bm, dl, by = c("set", "cohort"), all.x = TRUE)
# random sets of the same size, matched to the candidate genes on training mean-expression decile
mu <- colMeans(ALL$GSE232911$X); dec <- cut(rank(mu), 10, labels = FALSE); names(dec) <- names(mu); need <- table(dec[feats]); pool <- setdiff(shared, unique(c(T1, core_immune)))
NR <- 1000
rnd <- rbindlist(mclapply(1:NR, function(b) { set.seed(50000 + b); g <- unlist(lapply(names(need), function(d) sample(pool[dec[pool] == as.integer(d)], need[[d]])))
  e <- en_ext(sub(g), seed = 50000 + b); r <- sapply(c(as.list(EXT), SETS), function(co) ev(e$p, co)[["auc"]]); data.table(rep = b, k = e$k, cohort = c(EXT, paste0("Pooled_", names(SETS))), auc = r) }, mc.cores = NC))
fwrite(rnd, file.path(RES, "31_ML_random_sets.csv"))
rs <- rnd[, .(rnd_median = median(auc), rnd_q05 = quantile(auc, .05), rnd_q95 = quantile(auc, .95)), by = cohort]
bm <- merge(bm, rs, by = "cohort"); RL <- split(rnd$auc, rnd$cohort)
bm[, p_random := mapply(function(co, a) (1 + sum(RL[[co]] >= a)) / (1 + NR), cohort, auc)]          # one-sided: random sets at least as good
# seed dependence of lambda selection
sd_ <- rbindlist(mclapply(1:50, function(s) rbindlist(lapply(names(GS), function(g) { e <- en_ext(sub(GS[[g]]), seed = 7000 + s); data.table(set = g, seed = s, k = e$k, cohort = paste0("Pooled_", names(SETS)), auc = sapply(SETS, function(co) ev(e$p, co)[["auc"]])) })), mc.cores = NC))
bm <- merge(bm, sd_[, .(seed_median = median(auc), seed_min = min(auc), seed_max = max(auc)), by = .(set, cohort)], by = c("set", "cohort"), all.x = TRUE)
fwrite(bm, file.path(RES, "31_ML_benchmarks.csv")); cat("\nbenchmarks (pooled)\n"); print(bm[grepl("Pooled", cohort), .(cohort, set, n_features, n_nonzero, auc = round(auc, 3), lo = round(lo, 3), hi = round(hi, 3), p_dl = signif(delong_p_vs_full, 2), rnd_median = round(rnd_median, 3), rnd_q95 = round(rnd_q95, 3), p_random = signif(p_random, 2), seed_median = round(seed_median, 3))][order(cohort, -auc)])
# does the classifier add to the VSMC fraction? (cohort-adjusted logistic model, external samples)
adj <- rbindlist(lapply(names(SETS), function(s) { d <- rbindlist(lapply(SETS[[s]], function(n) data.table(co = n, y = Y[[n]], lp = as.numeric(scale(B$Full$p[[n]])), v = as.numeric(scale(FX[[n]][, "VSMC"])))))
  m0 <- glm(y ~ co + v, binomial, d); m1 <- glm(y ~ co + v + lp, binomial, d); c1 <- summary(m1)$coefficients
  data.table(cohort_set = s, lrt_p = anova(m0, m1, test = "LRT")[2, "Pr(>Chi)"], or_lp = exp(c1["lp", 1]), p_lp = c1["lp", 4], or_vsmc = exp(c1["v", 1]), p_vsmc = c1["v", 4], rho_lp_vsmc = cor(d$lp, d$v, method = "spearman")) }))
fwrite(adj, file.path(RES, "31_ML_VSMC_adjusted.csv")); print(adj)

# ---- 4. calibration, thresholds, PR-AUC ----
ap <- function(y, s) { o <- order(-s); yy <- y[o]; ss <- s[o]; tp <- cumsum(yy); n <- seq_along(yy); e <- !duplicated(ss, fromLast = TRUE); r <- tp[e] / sum(yy); pr <- tp[e] / n[e]; sum(diff(c(0, r)) * pr) }
oof <- Reduce(`+`, lapply(cv, `[[`, "P")) / RP
YT <- sapply(MOD, function(a) { r <- roc(y, oof[, a], quiet = TRUE, direction = "<", levels = 0:1); as.numeric(coords(r, "best", best.method = "youden", ret = "threshold", transpose = FALSE)$threshold[1]) })
bin <- function(k, n) { b <- binom.test(k, n)$conf.int; c(k / n, b[1], b[2]) }
met <- function(yy, p, thr, tn) { pr <- p >= thr; se <- bin(sum(pr & yy == 1), sum(yy == 1)); sp <- bin(sum(!pr & yy == 0), sum(yy == 0))
  data.table(threshold_type = tn, threshold = thr, sens = se[1], sens_lo = se[2], sens_hi = se[3], spec = sp[1], spec_lo = sp[2], spec_hi = sp[3], bal_acc = (se[1] + sp[1]) / 2) }
CO <- c(setNames(as.list(EXT), EXT), setNames(SETS, paste0("Pooled_", names(SETS))))
th <- rbindlist(lapply(MOD, function(m) rbindlist(c(lapply(names(CO), function(n) { d <- PX[model == m & cohort %in% CO[[n]]]; rbind(met(d$y, d$p, .5, "0.5"), met(d$y, d$p, YT[[m]], "Youden (training CV)"))[, `:=`(model = m, cohort = n)] }),
      list(rbind(met(y, oof[, m], .5, "0.5"), met(y, oof[, m], YT[[m]], "Youden (training CV)"))[, `:=`(model = m, cohort = "CV_GSE232911")])))))
fwrite(th, file.path(RES, "31_ML_thresholds.csv"))
calib <- function(yy, p) { p <- pmin(pmax(p, 1e-4), 1 - 1e-4); lp <- qlogis(p); f <- glm(yy ~ lp, family = binomial); s <- suppressWarnings(summary(f)$coefficients); o <- glm(yy ~ offset(lp), family = binomial)
  data.table(n_AAA = sum(yy), n_ctrl = sum(yy == 0), mean_pred = mean(p), prevalence = mean(yy), slope = s[2, 1], slope_lo = s[2, 1] - 1.96 * s[2, 2], slope_hi = s[2, 1] + 1.96 * s[2, 2],
             citl = coef(o)[[1]], citl_lo = coef(o)[[1]] - 1.96 * summary(o)$coefficients[1, 2], citl_hi = coef(o)[[1]] + 1.96 * summary(o)$coefficients[1, 2], brier = mean((p - yy)^2), brier_null = mean(yy) * (1 - mean(yy))) }
bap <- function(yy, p, B = 2000) { set.seed(9); i1 <- which(yy == 1); i0 <- which(yy == 0); z <- replicate(B, { i <- c(sample(i1, replace = TRUE), sample(i0, replace = TRUE)); c(ap(yy[i], p[i]), ap(1 - yy[i], -p[i])) })
  data.table(ap_AAA = ap(yy, p), ap_AAA_lo = quantile(z[1, ], .025), ap_AAA_hi = quantile(z[1, ], .975), ap_ctrl = ap(1 - yy, -p), ap_ctrl_lo = quantile(z[2, ], .025), ap_ctrl_hi = quantile(z[2, ], .975)) }
cl <- rbindlist(lapply(MOD, function(m) rbindlist(c(lapply(names(CO), function(n) { d <- PX[model == m & cohort %in% CO[[n]]]; cbind(model = m, cohort = n, calib(d$y, d$p), bap(d$y, d$p)) }),
      list(cbind(model = m, cohort = "CV_GSE232911", calib(y, oof[, m]), bap(y, oof[, m])))))))
fwrite(cl, file.path(RES, "31_ML_calibration_PRAUC.csv")); fwrite(data.table(y = y, oof), file.path(RES, "31_ML_nestedCV_meanOOF.csv"))
cat("\ncalibration / PR, elastic net\n"); print(cl[model == "ElasticNet"], digits = 3); print(th[model == "ElasticNet", .(cohort, threshold_type, threshold = round(threshold, 3), sens = round(sens, 2), spec = round(spec, 2), bal_acc = round(bal_acc, 2))])
# ---- 5. pairwise DeLong between algorithms ----
dm <- rbindlist(lapply(names(SETS), function(s) rbindlist(lapply(MOD[-1], function(m) { a <- PX[model == "ElasticNet" & cohort %in% SETS[[s]]]; b <- PX[model == m & cohort %in% SETS[[s]]]
  q <- roc.test(roc(a$y, a$p, quiet = TRUE, direction = "<", levels = 0:1), roc(b$y, b$p, quiet = TRUE, direction = "<", levels = 0:1), method = "delong", paired = TRUE); data.table(cohort_set = s, comparison = paste("ElasticNet vs", m), auc_en = q$estimate[[1]], auc_other = q$estimate[[2]], p = q$p.value) }))))
fwrite(dm, file.path(RES, "31_ML_DeLong_models.csv")); print(dm); print(head(sel, 30))
cat("done", round(as.numeric(difftime(Sys.time(), t0, units = "mins")), 1), "min\n")
