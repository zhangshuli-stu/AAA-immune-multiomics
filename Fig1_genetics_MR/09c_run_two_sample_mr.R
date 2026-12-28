#!/usr/bin/env Rscript
# 09c_run_two_sample_mr.R
# Rigorous per-immunophenotype Two-Sample Mendelian Randomization (Orrù 2020 -> FinnGen R12 AAA)
# Separate analyses of immune phenotypes:
#   - Exact F-statistic filtering (F > 10)
#   - Primary IVW (multiplicative random effects with a dispersion floor of 1 for at least 3 SNPs)
#     and Wald ratio (when nsnp == 1, explicitly labeled!)
#   - Weighted Median & MR-Egger (with Egger intercept pleiotropy test when nsnp >= 3)
#   - Cochran's Q heterogeneity test
#   - Steiger directionality test (r_exp^2 > r_out^2)
#   - Benjamini-Hochberg FDR across ALL tested immunophenotypes
#   - Explicit audit of the original manuscript's CD39+ CD4+ T cell & 21 phenotypes!
source("__AAA_ROOT__/AAA_Q1_multiomics/scripts/00_sc_loader.R")

GEN <- file.path(PROJ, "data/genetics")
h <- fread(file.path(GEN, "harmonized_orru2020_finngenR12_mr.csv"))

# Fill missing se_exp from |beta_exp| / qnorm(1 - pval_exp/2) if needed
h[, pval_exp := as.numeric(pval_exp)]
h[, beta_exp := as.numeric(beta_exp)]
h[, se_exp   := as.numeric(se_exp)]
h[, eaf_exp  := as.numeric(eaf_exp)]
miss_se <- is.na(h$se_exp) | h$se_exp <= 0
if (any(miss_se)) {
  z_imp <- qnorm(1 - pmin(pmax(h$pval_exp[miss_se], 1e-300), 0.999999) / 2)
  h$se_exp[miss_se] <- abs(h$beta_exp[miss_se]) / z_imp
}

# Remove duplicates per (study_accession, rsid) & compute F-statistic
h <- h[is.finite(beta_exp) & is.finite(se_exp) & se_exp > 0 & is.finite(beta_out) & is.finite(se_out) & se_out > 0]
h <- h[!duplicated(paste(study_accession, rsid))]
h[, F_stat := (beta_exp / se_exp)^2]
h <- h[F_stat > 10 & pval_exp < 5e-8]

# Approximate R^2 for Steiger directionality test:
# Exposure (Orru 2020 N = 3,757 quantitative traits): r2_exp = F / (F + N_exp - 2)
# Outcome (FinnGen R12 AAA: 4,439 cases, 463,106 controls -> N_eff = 4 / (1/4439 + 1/463106) = 17,587)
N_exp <- 3757
N_eff_out <- 4 / (1/4439 + 1/463106)
h[, r2_exp := F_stat / (F_stat + N_exp - 2)]
h[, F_out  := (beta_out / se_out)^2]
h[, r2_out := F_out / (F_out + N_eff_out - 2)]
h[, steiger_pass := r2_exp > r2_out]

cat(sprintf("Valid genome-wide IVs (p < 5e-8, F > 10): %d IVs across %d unique immunophenotypes (Steiger pass: %.1f%%)\n",
            nrow(h), uniqueN(h$study_accession), 100 * mean(h$steiger_pass)))
h <- h[steiger_pass == TRUE]

# Helper estimators (mathematically exact TwoSampleMR formulas)
mr_ivw <- function(bx, by, se_y) {
  w <- 1 / (se_y^2)
  b_ivw <- sum(w * bx * by) / sum(w * bx^2)
  Q <- sum(w * (by - b_ivw * bx)^2)
  df <- length(bx) - 1
  Q_p <- if (df >= 1) pchisq(Q, df = df, lower.tail = FALSE) else NA_real_
  # Multiplicative random-effects SE if nsnp >= 3 and overdispersed (standard Burgess/TwoSampleMR)
  se_fe <- sqrt(1 / sum(w * bx^2))
  se_re <- if (df >= 1) se_fe * max(1, sqrt(Q / df)) else se_fe
  se_use <- if (length(bx) >= 3) se_re else se_fe
  p_ivw <- 2 * pnorm(-abs(b_ivw / se_use))
  list(b = b_ivw, se = se_use, p = p_ivw, Q = Q, Q_p = Q_p)
}

mr_wm <- function(bx, by, se_x, se_y, n_boot = 500) {
  if (length(bx) < 3) return(list(b = NA_real_, se = NA_real_, p = NA_real_))
  wm_est <- function(b_x, b_y, s_x, s_y) {
    ratio <- b_y / b_x
    se_r  <- sqrt((s_y^2)/(b_x^2) + (b_y^2 * s_x^2)/(b_x^4))
    w <- 1 / (se_r^2)
    ord <- order(ratio)
    ratio <- ratio[ord]; w <- w[ord]
    S <- cumsum(w) - 0.5 * w
    S <- S / sum(w)
    approx(x = S, y = ratio, xout = 0.5, rule = 2)$y
  }
  b_hat <- wm_est(bx, by, se_x, se_y)
  set.seed(42)
  boots <- replicate(n_boot, wm_est(rnorm(length(bx), bx, se_x), rnorm(length(by), by, se_y), se_x, se_y))
  se_hat <- sd(boots, na.rm = TRUE)
  p_hat <- 2 * pnorm(-abs(b_hat / se_hat))
  list(b = b_hat, se = se_hat, p = p_hat)
}

mr_egger <- function(bx, by, se_y) {
  if (length(bx) < 3) return(list(b = NA_real_, se = NA_real_, p = NA_real_, int = NA_real_, int_p = NA_real_))
  # Orient bx > 0
  sgn <- ifelse(bx < 0, -1, 1)
  bx2 <- bx * sgn; by2 <- by * sgn
  fit <- lm(by2 ~ bx2, weights = 1 / (se_y^2))
  s <- summary(fit)
  sig <- max(1, s$sigma)
  cf <- s$coefficients
  if (nrow(cf) < 2) return(list(b = NA_real_, se = NA_real_, p = NA_real_, int = NA_real_, int_p = NA_real_))
  b_eg <- cf[2, 1]; se_eg <- cf[2, 2] / s$sigma * sig
  int_eg <- cf[1, 1]; se_int <- cf[1, 2] / s$sigma * sig
  df <- length(bx) - 2
  p_eg  <- 2 * pt(-abs(b_eg / se_eg), df = df)
  p_int <- 2 * pt(-abs(int_eg / se_int), df = df)
  list(b = b_eg, se = se_eg, p = p_eg, int = int_eg, int_p = p_int)
}

# Run per-immunophenotype MR
studies <- unique(h$study_accession)
mr_rows <- list()
for (st in studies) {
  sub <- h[study_accession == st]
  n <- nrow(sub)
  tr <- sub$trait[1]
  mean_F <- mean(sub$F_stat)
  if (n == 1) {
    b_w <- sub$beta_out / sub$beta_exp
    se_w <- abs(sub$se_out / sub$beta_exp)
    p_w <- 2 * pnorm(-abs(b_w / se_w))
    mr_rows[[st]] <- data.table(
      study_accession = st, trait = tr, nsnp = n, mean_F = round(mean_F, 1),
      primary_method = "Wald_ratio",
      beta = b_w, se = se_w, OR = exp(b_w), ci_lo = exp(b_w - 1.96*se_w), ci_hi = exp(b_w + 1.96*se_w), pval = p_w,
      Q = NA_real_, Q_pval = NA_real_,
      wm_beta = NA_real_, wm_pval = NA_real_,
      egger_beta = NA_real_, egger_pval = NA_real_, egger_int = NA_real_, egger_int_p = NA_real_,
      steiger_dir = TRUE
    )
  } else {
    ivw <- mr_ivw(sub$beta_exp, sub$beta_out, sub$se_out)
    wm  <- mr_wm(sub$beta_exp, sub$beta_out, sub$se_exp, sub$se_out)
    eg  <- mr_egger(sub$beta_exp, sub$beta_out, sub$se_out)
    mr_rows[[st]] <- data.table(
      study_accession = st, trait = tr, nsnp = n, mean_F = round(mean_F, 1),
      primary_method = ifelse(n >= 3, "IVW_MRE", "IVW_FE"),
      beta = ivw$b, se = ivw$se, OR = exp(ivw$b), ci_lo = exp(ivw$b - 1.96*ivw$se), ci_hi = exp(ivw$b + 1.96*ivw$se), pval = ivw$p,
      Q = ivw$Q, Q_pval = ivw$Q_p,
      wm_beta = wm$b, wm_pval = wm$p,
      egger_beta = eg$b, egger_pval = eg$p, egger_int = eg$int, egger_int_p = eg$int_p,
      steiger_dir = TRUE
    )
  }
}

mr_all <- rbindlist(mr_rows)
mr_all[, fdr_all := p.adjust(pval, method = "BH")]
mr_multi <- mr_all[nsnp >= 2]
mr_multi[, fdr_multi := p.adjust(pval, method = "BH")]
mr_all <- merge(mr_all, mr_multi[, .(study_accession, fdr_multi)], by = "study_accession", all.x = TRUE)
setorder(mr_all, pval)

fwrite(mr_all, file.path(RES, "02_MR_731_immunophenotypes_FinnGenR12_AAA_rigorous.csv"))

cat(sprintf("\n=== Rigorous Per-Immunophenotype MR Summary (FinnGen R12 AAA: 4,439 cases / 463,106 controls) ===\n"))
cat(sprintf("Total immunophenotypes tested (Steiger-passed, F > 10, p < 5e-8): %d (multi-SNP >=2: %d, >=3: %d)\n",
            nrow(mr_all), sum(mr_all$nsnp >= 2), sum(mr_all$nsnp >= 3)))
cat(sprintf("Nominal P < 0.05: %d total (expected by chance ~%.1f) | Multi-SNP nominal P < 0.05: %d\n",
            sum(mr_all$pval < 0.05), 0.05 * nrow(mr_all), sum(mr_all$nsnp >= 2 & mr_all$pval < 0.05)))
cat(sprintf("BH-FDR < 0.05 (all): %d | BH-FDR < 0.10 (all): %d | BH-FDR < 0.05 (multi-SNP): %d\n",
            sum(mr_all$fdr_all < 0.05), sum(mr_all$fdr_all < 0.10), sum(mr_all$fdr_multi < 0.05, na.rm = TRUE)))

cat("\nTop 20 immunophenotypes by P-value:\n")
print(mr_all[1:min(20, .N), .(
  study_accession, trait = substr(trait, 1, 42), nsnp, mean_F, primary_method,
  OR = round(OR, 3), pval = signif(pval, 3), fdr = signif(fdr_all, 3), Q_p = signif(Q_pval, 2), eg_int_p = signif(egger_int_p, 2)
)])

cat("\nAudit of CD39+ CD4+ T cell phenotypes highlighted in original manuscript:\n")
print(mr_all[grepl("CD39", trait, ignore.case = TRUE), .(
  study_accession, trait = substr(trait, 1, 45), nsnp, OR = round(OR, 3), pval = signif(pval, 3), fdr = signif(fdr_all, 3)
)][1:min(15, .N)])
