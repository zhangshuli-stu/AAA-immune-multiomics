#!/usr/bin/env Rscript
# 29_deconv_quality_meta_robustness.R
# Reviewer checks for the bulk deconvolution (Fig. 4):
#   1) fit quality per bulk sample: Pearson r and RMSE between the signature-gene profile and its reconstruction,
#      with a CIBERSORT-style empirical P from permuted mixtures;
#   2) accuracy on simulated bulk mixtures with known cell fractions, built from single cells
#      (same reference; reference from the other scRNA-seq cohort; plus unmodelled cell types);
#   3) meta-analysis robustness: Hartung–Knapp–Sidik–Jonkman CI, leave-one-cohort-out, and the way
#      GSE232911's 246 samples are reduced to 76 AAA and 13 control individuals.
# The reference, signature genes and nu-SVR are taken verbatim from script 06 (evaluated from its source),
# and the deconvolution is checked to reproduce results/04_bulk_deconvolution_5cohorts.csv exactly.
t0 <- Sys.time()
S06 <- "__AAA_ROOT__/AAA_Q1_multiomics/scripts/06_deconvolution_meta_and_ml_shap.R"
ex <- parse(S06); dp <- vapply(ex, function(e) paste(deparse(e), collapse = " "), "")
i1 <- grep("^deconv_svr <- function", dp)
for (i in seq_len(i1)) eval(ex[[i]], globalenv())          # loader, reference, signature, deconv_svr
set.seed(20261223)
RES2 <- "__AAA_ROOT__/AAA_Q1_multiomics/results"
cat("signature genes:", length(sig_genes), " cell types:", length(cts_ref), "\n")

# nu-SVR as in script 06, also returning the fit diagnostics
svr_fit <- function(y, X) {
  best <- list(rmse = Inf)
  for (nu_val in c(0.25, 0.5, 0.75)) {
    fit <- svm(x = X, y = y, type = "nu-regression", kernel = "linear", nu = nu_val, scale = FALSE)
    w0 <- as.numeric(t(fit$coefs) %*% fit$SV); w0[w0 < 0] <- 0
    w <- if (sum(w0) > 0) w0 / sum(w0) else w0
    pred <- as.numeric(X %*% w); rmse <- sqrt(mean((y - pred)^2))   # selection criterion of script 06
    if (rmse < best$rmse) best <- list(rmse = rmse, w = w, w0 = w0, nu = nu_val)
  }
  rec <- as.numeric(X %*% best$w0)                                  # reconstruction with the non-negative coefficients
  best$r <- if (sd(rec) > 0) cor(y, rec) else 0
  best$rmse_fit <- sqrt(mean((y - rec)^2))
  best
}
deconv2 <- function(E, X = X_sig, genes = sig_genes) {
  Y <- scale(E[genes, , drop = FALSE])
  out <- lapply(seq_len(ncol(Y)), function(j) { y <- Y[, j]; y[!is.finite(y)] <- 0; svr_fit(y, X) })
  list(P = t(sapply(out, `[[`, "w")) |> `dimnames<-`(list(colnames(Y), colnames(X))),
       diag = data.table(sample = colnames(Y), r = sapply(out, `[[`, "r"), rmse = sapply(out, `[[`, "rmse_fit"), nu = sapply(out, `[[`, "nu")))
}

# ---------------- 1. fit quality of the published deconvolution ----------------
old <- fread(file.path(RES2, "04_bulk_deconvolution_5cohorts.csv"))
fq <- list(); dev <- c()
for (nm in cohorts_use) {
  d <- deconv2(bulk[[nm]]$E)
  o <- as.matrix(old[cohort == nm][match(rownames(d$P), sample), ..cts_ref])
  dev[nm] <- max(abs(o - d$P[, cts_ref]))
  # CIBERSORT-style null: 500 mixtures drawn by permuting each sample's signature-gene values
  Ysig <- bulk[[nm]]$E[sig_genes, ]
  null_r <- vapply(1:500, function(b) {
    y <- scale(sample(Ysig[, sample.int(ncol(Ysig), 1)]))[, 1]; svr_fit(y, X_sig)$r }, 0)
  d$diag[, p_perm := vapply(r, function(x) (1 + sum(null_r >= x)) / (1 + length(null_r)), 0)]
  d$diag[, `:=`(cohort = nm, null_r_q95 = quantile(null_r, 0.95))]
  fq[[nm]] <- merge(d$diag, bulk[[nm]]$meta[, .(sample, group)], by = "sample", sort = FALSE)
}
cat("max |difference| from published fractions per cohort:\n"); print(signif(dev, 3))
stopifnot(all(dev < 1e-8))
fq <- rbindlist(fq)
fwrite(fq, file.path(RES2, "04_deconv_fit_quality_per_sample.csv"))
print(fq[, .(n = .N, r_median = median(r), r_min = min(r), rmse_median = median(rmse), p_lt_0.05 = mean(p_perm < 0.05),
             null_r_q95 = null_r_q95[1]), by = cohort])

# ---------------- 2. simulated bulk mixtures with known cell fractions ----------------
cat("\n=== simulated mixtures ===\n")
cell_cpm <- function(sc) {                                         # per-cell CPM over the shared gene universe
  m <- sc$counts[univ_genes, ]; ls <- Matrix::colSums(m); ls[ls == 0] <- 1
  m %*% Matrix::Diagonal(x = 1e6 / ls)
}
sig_from <- function(rm) {                                         # signature selection rule of script 06
  unique(unlist(lapply(cts_ref, function(cc) {
    other <- setdiff(cts_ref, cc); fc <- rm[, cc] - apply(rm[, other, drop = FALSE], 1, max)
    ok <- which(rm[, cc] >= 4.5 & fc > 0.6); if (length(ok) < 20) ok <- order(fc, decreasing = TRUE)[1:35]
    ord <- ok[order(fc[ok], decreasing = TRUE)]; rownames(rm)[ord[seq_len(min(45, length(ord)))]] })))
}
REF <- list(both = list(X = X_sig, genes = sig_genes))
for (nm in c("disc", "val")) {
  rm <- log2((if (nm == "disc") ref_d else ref_v)[, cts_ref] + 1); g <- sig_from(rm)
  REF[[nm]] <- list(X = scale(rm[g, cts_ref]), genes = g)
}
SC <- list(disc = sc_disc, val = sc_val)
CPM <- lapply(SC, cell_cpm)
GRP <- lapply(SC, function(s) map_deconv(s$obs$ct))
print(sapply(GRP, function(g) table(factor(g, levels = cts_ref))))
simulate <- function(src, ref, n_mix = 300, n_cells = 1000, unk = c(0, 0)) {
  g <- GRP[[src]]; idx <- split(seq_along(g), factor(g, levels = cts_ref)); unk_idx <- which(is.na(g))
  truth <- matrix(0, n_mix, length(cts_ref), dimnames = list(NULL, cts_ref)); mix <- matrix(0, nrow(CPM[[src]]), n_mix)
  for (b in seq_len(n_mix)) {
    p <- rgamma(length(cts_ref), 1); p <- p / sum(p)                  # Dirichlet(1) cell fractions
    fu <- runif(1, unk[1], unk[2])                                     # share of cells from types outside the reference
    nk <- as.vector(rmultinom(1, round(n_cells * (1 - fu)), p)); nu_ <- round(n_cells * fu)
    cells <- c(unlist(mapply(function(ix, k) ix[sample.int(length(ix), k, replace = TRUE)], idx, nk)),
               if (nu_ > 0) unk_idx[sample.int(length(unk_idx), nu_, replace = TRUE)])
    mix[, b] <- Matrix::rowMeans(CPM[[src]][, cells, drop = FALSE])
    truth[b, ] <- nk / sum(nk)                                         # truth among the 11 modelled types
  }
  rownames(mix) <- univ_genes
  est <- deconv2(log2(mix + 1), REF[[ref]]$X, REF[[ref]]$genes)
  list(truth = truth, est = est$P[, cts_ref], fit = est$diag)
}
SCN <- list(
  list(id = "same_disc", src = "disc", ref = "both", unk = c(0, 0)),
  list(id = "same_val",  src = "val",  ref = "both", unk = c(0, 0)),
  list(id = "cross_disc_to_val", src = "val",  ref = "disc", unk = c(0, 0)),
  list(id = "cross_val_to_disc", src = "disc", ref = "val",  unk = c(0, 0)),
  list(id = "cross_unk_disc_to_val", src = "val",  ref = "disc", unk = c(0.1, 0.4)),
  list(id = "cross_unk_val_to_disc", src = "disc", ref = "val",  unk = c(0.1, 0.4)))
sim_long <- list(); acc <- list()
for (s in SCN) {
  r <- simulate(s$src, s$ref, unk = s$unk)
  L <- data.table(scenario = s$id, mix = rep(seq_len(nrow(r$truth)), length(cts_ref)), celltype = rep(cts_ref, each = nrow(r$truth)),
                  truth = as.vector(r$truth), est = as.vector(r$est))
  sim_long[[s$id]] <- L
  acc[[s$id]] <- L[, .(pearson = cor(truth, est), spearman = cor(truth, est, method = "spearman"),
                       rmse = sqrt(mean((est - truth)^2)), bias = mean(est - truth), slope = coef(lm(est ~ truth))[2]), by = .(scenario, celltype)]
  cat(s$id, ": median r across cell types =", round(median(acc[[s$id]]$pearson), 2), "; fit r median =", round(median(r$fit$r), 2), "\n")
}
sim_long <- rbindlist(sim_long); acc <- rbindlist(acc)
fwrite(sim_long, file.path(RES2, "04_deconv_simulation_mixtures.csv.gz"))
fwrite(acc, file.path(RES2, "04_deconv_simulation_accuracy.csv"))
print(dcast(acc, celltype ~ scenario, value.var = "pearson")[, lapply(.SD, function(x) if (is.numeric(x)) round(x, 2) else x)])

# ---------------- 3. meta-analysis robustness ----------------
cat("\n=== meta-analysis robustness ===\n")
dc <- old
hg <- function(x1, x0) {                                           # Hedges' g and variance, as in script 06
  n1 <- length(x1); n0 <- length(x0); sp <- sqrt(((n1 - 1) * var(x1) + (n0 - 1) * var(x0)) / (n1 + n0 - 2))
  if (!is.finite(sp) || sp < 1e-12) return(c(g = 0, vi = (n1 + n0) / (n1 * n0), n1 = n1, n0 = n0))
  g <- (1 - 3 / (4 * (n1 + n0 - 2) - 1)) * (mean(x1) - mean(x0)) / sp
  c(g = g, vi = (n1 + n0) / (n1 * n0) + g^2 / (2 * (n1 + n0)), n1 = n1, n0 = n0)
}
meta <- function(y, v) {                                           # DerSimonian–Laird tau^2; Wald and Hartung–Knapp CIs
  k <- length(y); w <- 1 / v; mf <- sum(w * y) / sum(w); Q <- sum(w * (y - mf)^2)
  tau2 <- max(0, (Q - (k - 1)) / (sum(w) - sum(w^2) / sum(w)))
  wr <- 1 / (v + tau2); mu <- sum(wr * y) / sum(wr); se <- sqrt(1 / sum(wr))
  q <- sum(wr * (y - mu)^2) / (k - 1); se_hk <- sqrt(q / sum(wr)); tq <- qt(0.975, k - 1)
  data.table(k = k, g = mu, lo_dl = mu - 1.96 * se, hi_dl = mu + 1.96 * se, p_dl = 2 * pnorm(-abs(mu / se)),
             lo_hk = mu - tq * se_hk, hi_hk = mu + tq * se_hk, p_hk = 2 * pt(-abs(mu / se_hk), k - 1),
             # modified HK (q floored at 1) never narrower than the DL interval
             lo_hkm = mu - tq * se * sqrt(max(1, q)), hi_hkm = mu + tq * se * sqrt(max(1, q)), p_hkm = 2 * pt(-abs(mu / (se * sqrt(max(1, q)))), k - 1),
             tau2 = tau2, I2 = if (Q > 0) max(0, (Q - (k - 1)) / Q * 100) else 0)
}
d232 <- dc[cohort == "GSE232911"]
d232[, nseg := uniqueN(thrombus), by = patient]
G232 <- list(                                                       # ways to reduce GSE232911 to one value per individual
  all_mean     = d232[, lapply(.SD, mean), by = .(patient, group), .SDcols = cts_ref],                       # published
  covered_only = d232[thrombus != "Thrombus-free" | group == "Control", lapply(.SD, mean), by = .(patient, group), .SDcols = cts_ref],
  media_only   = d232[tunica == "Media", lapply(.SD, mean), by = .(patient, group), .SDcols = cts_ref],
  adventitia_only = d232[tunica == "Adventitia", lapply(.SD, mean), by = .(patient, group), .SDcols = cts_ref],
  one_sample   = d232[tunica == "Media" & (thrombus != "Thrombus-free" | group == "Control")][, .SD[1], by = patient][, c("patient", "group", cts_ref), with = FALSE])
OTH <- list(GSE57691 = dc[cohort == "GSE57691" & group %in% c("AAA", "Control")], GSE47472 = dc[cohort == "GSE47472" & group %in% c("AAA", "Control")],
            GSE183464 = dc[cohort == "GSE183464" & group %in% c("AAA", "Control")])
es <- function(L) rbindlist(lapply(names(L), function(cn) rbindlist(lapply(cts_ref, function(cc) {
  h <- hg(L[[cn]][group == "AAA"][[cc]], L[[cn]][group == "Control"][[cc]]); data.table(cohort = cn, celltype = cc, g = h[["g"]], vi = h[["vi"]], n1 = h[["n1"]], n0 = h[["n0"]]) }))))
rob <- list()
for (agg in names(G232)) {
  E <- es(c(list(GSE232911 = G232[[agg]]), OTH))
  rob[[length(rob) + 1]] <- E[, meta(g, vi), by = celltype][, `:=`(analysis = "all_4", gse232911 = agg)]
  if (agg == "all_mean") {
    for (drop in unique(E$cohort)) rob[[length(rob) + 1]] <- E[cohort != drop, meta(g, vi), by = celltype][, `:=`(analysis = paste0("drop_", drop), gse232911 = agg)]
    es_main <- E
  }
}
rob <- rbindlist(rob)
rob[, `:=`(fdr_dl = p.adjust(p_dl, "BH"), fdr_hk = p.adjust(p_hk, "BH"), fdr_hkm = p.adjust(p_hkm, "BH")), by = .(analysis, gse232911)]
# sample-level LMM in GSE232911 (all 246 samples; patient random intercept; layer and thrombus as covariates)
lmm232 <- rbindlist(lapply(cts_ref, function(cc) {
  dd <- copy(d232); yy <- dd[[cc]]
  if (sd(yy) == 0) return(data.table(celltype = cc, beta_sd = NA_real_, se = NA_real_, p = NA_real_, singular = NA))
  dd[, y := yy / sd(yy)][, grp := factor(group, levels = c("Control", "AAA"))]
  f <- suppressMessages(lmerTest::lmer(y ~ grp + tunica + (1 | patient), data = dd))
  cf <- summary(f)$coefficients["grpAAA", ]
  data.table(celltype = cc, beta_sd = cf[["Estimate"]], se = cf[["Std. Error"]], p = cf[["Pr(>|t|)"]], singular = lme4::isSingular(f))
}))[, fdr := p.adjust(p, "BH")]
n232 <- sapply(G232, function(x) paste(x[, .N, by = group][order(group)]$N, collapse = "/"))
cat("GSE232911 n (AAA/Control) per aggregation:\n"); print(n232)
rob[, n_232911 := n232[gse232911]]
fwrite(rob, file.path(RES2, "04_deconv_meta_robustness.csv"))
fwrite(es_main, file.path(RES2, "04_deconv_meta_effect_sizes.csv"))
fwrite(lmm232, file.path(RES2, "04_deconv_GSE232911_sample_LMM.csv"))
show <- rob[celltype %in% c("CD8_GZMK", "B_Plasma", "VSMC", "Fibroblast", "Mac_C1Q_Res", "Cytotoxic_CD8_NK")]
print(show[, .(celltype, analysis, gse232911, k, g = round(g, 2), dl = sprintf("%.2f–%.2f", lo_dl, hi_dl), fdr_dl = signif(fdr_dl, 2),
               hk = sprintf("%.2f–%.2f", lo_hk, hi_hk), p_hk = signif(p_hk, 2), fdr_hk = signif(fdr_hk, 2), I2 = round(I2))][order(celltype)])
print(lmm232)
cat("done in", round(as.numeric(difftime(Sys.time(), t0, units = "mins")), 1), "min\n")
