#!/usr/bin/env Rscript
# 27_immunometabolism_S2_aggregation.R — full metabolic x phenotype coupling table for Supplementary Table S2,
# with the aggregation sensitivity analyses requested in review.
# Re-scores the macrophages exactly as 05_immunometabolism_corrected.R (same loader, gene sets, UCell maxRank = 1500;
# UCell ranks genes within each cell, so scoring macrophages alone gives the same scores) and, per cohort and pair:
#   cell level        : n cells, n patients, unadjusted Spearman rho, overlap-free depth-adjusted partial Spearman rho
#                       (log10 nCount, nFeature) — reproduced and checked against results/03_..._corrected.csv
#   pseudobulk        : patient x macrophage subtype units with >= 15 cells (as in 05): Spearman rho, 95% CI, n units, n patients
#   patient only      : one unit per patient (mean over all its macrophages, >= 15 cells): Spearman rho, 95% CI
#   pseudobulk, depth-adjusted: partial Spearman across the same units, adjusted for the unit means of log10 nCount and nFeature
#   pseudobulk LMM    : z(pheno) ~ z(metab) + subtype + z(mean log10 nCount) + z(mean nFeature) + (1 | patient) on the
#                       pseudobulk units: beta, 95% CI (Satterthwaite)
# 95% CI for Spearman rho: Fisher z with the Bonett-Wright SE sqrt((1 + rho^2 / 2) / (n - 3)).
# BH FDR within each cohort across the 98 pairs, separately for every analysis.
# Output: results/03_macrophage_metab_pheno_S2_full.csv, results/03_macrophage_geneset_overlap.csv,
#         results/03_macrophage_genesets.csv
t0 <- Sys.time()
DOC <- "__AAA_ROOT__/AAA_Q1_multiomics"
ex <- parse(file.path(DOC, "scripts/05_immunometabolism_corrected.R"))
dp <- sapply(ex, function(e) paste(deparse(e), collapse = " "))
k_end <- grep("^run_cohort_metab <- function", dp) - 1L
for (k in seq_len(k_end)) eval(ex[[k]], globalenv())      # loader, packages, Hallmark table, metab_sets, pheno_sets
RES_OUT <- file.path(DOC, "results")                       # the loader points RES at the original scratch project
stopifnot(length(metab_sets) == 14, length(pheno_sets) == 7)

mac_cts <- c("Mac SPP1+ LAM", "Mac CD163+ LYVE1+", "Mac C1Q+ other", "Mono/Mac IL1B+")
fz_ci <- function(r, n) {                                  # Fisher z CI with the Bonett-Wright SE
  if (is.na(r) || n < 4) return(c(NA_real_, NA_real_))
  se <- sqrt((1 + r^2 / 2) / (n - 3)); z <- atanh(r)
  tanh(z + c(-1, 1) * qnorm(0.975) * se)
}
sp <- function(x, y) { r <- suppressWarnings(cor.test(x, y, method = "spearman")); c(unname(r$estimate), r$p.value) }

run <- function(cohort) {
  message(sprintf("[%s] loading", cohort))
  sc  <- load_sc(cohort, include_ctrl = FALSE)
  idx <- which(sc$obs$ct %in% mac_cts)
  mat <- sc$counts[, idx]; obs <- sc$obs[idx]; rm(sc); gc()
  message(sprintf("[%s] scoring %d macrophages from %d patients", cohort, ncol(mat), uniqueN(obs$patient)))
  s1 <- ScoreSignatures_UCell(mat, features = c(metab_sets, pheno_sets), maxRank = 1500, ncores = 4)
  colnames(s1) <- sub("_UCell$", "", colnames(s1))
  ov_sets <- list()
  for (mn in names(metab_sets)) for (pn in names(pheno_sets)) {
    ov <- intersect(metab_sets[[mn]], pheno_sets[[pn]])
    if (length(ov) > 0) ov_sets[[paste0(mn, "__no__", pn)]] <- setdiff(metab_sets[[mn]], ov)
  }
  s2 <- ScoreSignatures_UCell(mat, features = ov_sets, maxRank = 1500, ncores = 4)
  colnames(s2) <- sub("_UCell$", "", colnames(s2))
  detected <- rownames(mat)[Matrix::rowSums(mat) > 0]
  c1 <- log10(obs$nCount + 1); c2 <- obs$nFeature

  out <- list()
  for (mn in names(metab_sets)) for (pn in names(pheno_sets)) {
    key <- paste0(mn, "__no__", pn)
    x_raw <- s1[, mn]; x <- if (key %in% colnames(s2)) s2[, key] else x_raw; y <- s1[, pn]
    raw <- sp(x_raw, y)
    pc  <- pcor.test(x, y, data.frame(c1, c2), method = "spearman")
    d   <- data.table(pt = obs$patient, ct = obs$ct, x, y, c1, c2)
    pb  <- d[, .(x = mean(x), y = mean(y), c1 = mean(c1), c2 = mean(c2), n = .N), by = .(pt, ct)][n >= 15]
    ptl <- d[, .(x = mean(x), y = mean(y), n = .N), by = pt][n >= 15]
    r_pb <- sp(pb$x, pb$y); r_pt <- sp(ptl$x, ptl$y)
    pbd  <- pcor.test(pb$x, pb$y, pb[, .(c1, c2)], method = "spearman")
    pb[, `:=`(zx = as.numeric(scale(x)), zy = as.numeric(scale(y)))]
    pb[, `:=`(zc1 = as.numeric(scale(c1)), zc2 = as.numeric(scale(c2)))]
    m  <- suppressMessages(lmer(zy ~ zx + ct + zc1 + zc2 + (1 | pt), data = pb))
    cf <- summary(m)$coefficients["zx", ]; q <- qt(0.975, cf[["df"]])
    out[[key]] <- data.table(
      cohort, metab = mn, pheno = pn, n_overlap_removed = length(intersect(metab_sets[[mn]], pheno_sets[[pn]])),
      overlap_genes = paste(sort(intersect(metab_sets[[mn]], pheno_sets[[pn]])), collapse = ", "),
      n_cells = nrow(d), n_patients = uniqueN(d$pt),
      rho_unadj = raw[1], p_unadj = raw[2], rho_partial_depth = unname(pc$estimate), p_partial_depth = pc$p.value,
      n_pb_units = nrow(pb), n_pb_patients = uniqueN(pb$pt), rho_pseudobulk = r_pb[1], p_pseudobulk = r_pb[2],
      pb_ci_lo = fz_ci(r_pb[1], nrow(pb))[1], pb_ci_hi = fz_ci(r_pb[1], nrow(pb))[2],
      rho_pb_depth = unname(pbd$estimate), p_pb_depth = pbd$p.value,
      n_pt_units = nrow(ptl), rho_patient = r_pt[1], p_patient = r_pt[2],
      pt_ci_lo = fz_ci(r_pt[1], nrow(ptl))[1], pt_ci_hi = fz_ci(r_pt[1], nrow(ptl))[2],
      lmm_beta = cf[["Estimate"]], lmm_ci_lo = cf[["Estimate"]] - q * cf[["Std. Error"]],
      lmm_ci_hi = cf[["Estimate"]] + q * cf[["Std. Error"]], lmm_p = cf[["Pr(>|t|)"]], lmm_singular = isSingular(m))
  }
  res <- rbindlist(out)
  for (v in c("partial_depth", "pseudobulk", "pb_depth", "patient")) set(res, j = paste0("fdr_", v), value = p.adjust(res[[paste0("p_", v)]], "BH"))
  res[, fdr_lmm := p.adjust(lmm_p, "BH")]
  list(res = res, detected = detected)
}

R <- lapply(c("discovery", "validation"), run)
full <- rbindlist(lapply(R, `[[`, "res"))

# reproduction check against the published table
old <- fread(file.path(RES_OUT, "03_macrophage_metab_pheno_correlations_corrected.csv"))
chk <- merge(full, old, by = c("cohort", "metab", "pheno"), suffixes = c("", ".old"))
dev <- chk[, .(raw = max(abs(rho_unadj - rho_unadj.old)), adj = max(abs(rho_partial_depth - rho_partial_depth.old)),
               pb = max(abs(rho_pseudobulk - rho_pseudobulk.old), na.rm = TRUE), units = max(abs(n_pb_units - n_pb_units.old)))]
message("max deviation from published values: "); print(dev)
stopifnot(nrow(chk) == 196, dev$raw < 1e-6, dev$adj < 1e-6, dev$pb < 1e-6, dev$units == 0)

fwrite(full, file.path(RES_OUT, "03_macrophage_metab_pheno_S2_full.csv"))
# gene sets: definition, source (matched to the Hallmark table), genes detected in each cohort's macrophage matrix
hall <- msig_h[, .(genes = list(sort(unique(target)))), by = source]
gs <- rbindlist(lapply(c(names(metab_sets), names(pheno_sets)), function(nm) {
  g <- sort(unique(c(metab_sets, pheno_sets)[[nm]]))
  h <- hall[sapply(genes, function(z) setequal(z, g))]$source
  data.table(set = nm, type = if (nm %in% names(metab_sets)) "Metabolic" else "Phenotype",
             source = if (length(h)) paste0("MSigDB Hallmark: HALLMARK_", h[1]) else "Curated",
             n_genes = length(g), n_detected_discovery = sum(g %in% R[[1]]$detected),
             n_detected_validation = sum(g %in% R[[2]]$detected), genes = paste(g, collapse = ", "))
}))
fwrite(gs, file.path(RES_OUT, "03_macrophage_genesets.csv"))
message(sprintf("done in %.1f min", as.numeric(difftime(Sys.time(), t0, units = "mins"))))
