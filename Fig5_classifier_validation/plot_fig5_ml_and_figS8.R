#!/usr/bin/env Rscript
# plot_fig5_ml_and_figS8.R — Fig. 5d (benchmark) and Supplementary Fig. S8 (classifier robustness; Fig. S5 in manuscript).
# Uses GSE47472 re-aligned results (scripts 34, 35). Fig. 5a-c are drawn by plot_fig5_candidate_genes.R.
# Inputs: scripts 06b/06c (published models) and 31 (nested CV, normalization, benchmarks, calibration).
source("__AAA_ROOT__/AAA_Q1_multiomics/scripts/15_plot_theme.R")
suppressPackageStartupMessages(library(pROC))
mns <- function(x) gsub("-", "\u2212", x, fixed = TRUE)
num_lab <- function(b) mns(format(b, trim = TRUE, drop0trailing = TRUE))
MODN <- c(ElasticNet = "Elastic net", LASSO = "LASSO", RandomForest = "Random forest", XGBoost = "XGBoost")
MOD <- setNames(c(COL$ink, COL$blue, COL$teal, COL$amber), MODN)
ss0 <- rd("04_ElasticNet_LinearSHAP_summary.csv"); sv0 <- rd("04_ElasticNet_LinearSHAP_top20_values.csv"); xv0 <- rd("04_XGBoost_TreeSHAP_external_values.csv"); xs0 <- rd("04_XGBoost_TreeSHAP_external_summary.csv")
PX <- rd("31_ML_external_predictions.csv"); cvs <- rd("31_ML_nestedCV_summary.csv"); bm0 <- rd("31_ML_benchmarks.csv"); nr0 <- rd("31_ML_normalization.csv")
cl0 <- rd("31_ML_calibration_PRAUC.csv"); th0 <- rd("31_ML_thresholds.csv"); sel <- rd("31_ML_selection_frequency.csv"); oof <- rd("31_ML_nestedCV_meanOOF.csv")
hd5 <- function(a, b) sprintf("%s<br><span style='font-size:5.2pt;color:#6E6E6E'>%s</span>", a, b)
aci <- function(y, p) { r <- roc(y, p, quiet = TRUE, direction = "<", levels = 0:1); z <- as.numeric(ci.auc(r)); list(auc = z[2], ci_lo = z[1], ci_hi = z[3]) }

make <- function(EXT, tag, pooled) {
  suf <- if (nzchar(tag)) paste0("_", tag) else ""
  px <- PX[cohort %in% EXT]; nE <- px[model == "ElasticNet", .N, by = cohort]; nE <- setNames(nE$N, nE$cohort)
  # ---- Fig. 5 ----
  split_lab <- c(CV = hd5("GSE232911", "nested CV, n = 89"), setNames(hd5(EXT, sprintf("n = %d", nE[EXT])), EXT), Pooled = hd5("Pooled external", sprintf("n = %d", sum(nE))))
  auc <- rbind(cvs[, .(model, cohort = "CV", auc, ci_lo, ci_hi)], px[, aci(y, p), by = .(model, cohort)], px[, aci(y, p), by = model][, cohort := "Pooled"], use.names = TRUE)
  auc[, block := factor(fifelse(cohort == "CV", "cv", "ext"), levels = c("cv", "ext"))]
  auc[, split := factor(split_lab[cohort], levels = split_lab)][, model := factor(MODN[model], levels = rev(MODN))]
  # --- 5a: AUC grid (no title; colour bar in the empty top-left corner; a gap separates CV from the external tests) ---
  F5A_LEG <- c(-0.126, 1.175)   # colour-bar anchor (top-left), panel npc; bar + end labels must stay right of the page edge
  p5a <- ggplot(auc, aes(split, model, fill = auc)) +
    geom_tile(colour = "white", linewidth = 0.5) +
    geom_text(aes(label = sprintf("%.2f", auc), colour = auc > 0.82), size = pt2mm(6.2), fontface = "bold", nudge_y = 0.15) +
    geom_text(aes(label = sprintf("%.2f–%.2f", ci_lo, ci_hi), colour = auc > 0.82), size = pt2mm(5), nudge_y = -0.20) +
    facet_grid(~ block, scales = "free_x", space = "free_x") +
    scale_colour_manual(values = c(`TRUE` = "white", `FALSE` = COL$ink), guide = "none") +
    scale_fill_gradientn(colours = sequential_hcl(9, "Blues 3", rev = TRUE), limits = c(0.5, 1), breaks = c(0.5, 0.75, 1),
                         labels = num_lab, name = "AUC") +
    scale_x_discrete(position = "top", expand = c(0, 0)) + scale_y_discrete(expand = c(0, 0)) +
    guides(fill = guide_colourbar(direction = "horizontal", title.position = "top", title.hjust = 0,
                                  theme = theme(legend.key.width = unit(10, "mm"), legend.key.height = unit(1.6, "mm"),
                                                legend.ticks = element_blank()))) +
    labs(title = NULL, subtitle = NULL, x = NULL, y = NULL) +
    theme(axis.line = element_blank(), axis.ticks = element_blank(), strip.text = element_blank(), strip.background = element_blank(),
          axis.text.x.top = ggtext::element_markdown(lineheight = 1.1, margin = margin(b = 2)), panel.spacing.x = unit(1.6, "mm"),
          legend.position = "inside", legend.position.inside = F5A_LEG, legend.justification.inside = c(0, 1),
          legend.background = element_blank(), legend.margin = margin(0, 0, 0, 0), plot.margin = margin(7, 4, 3, 3))
  en <- px[model == "ElasticNet"]
  rc <- function(d, nm) { r <- roc(d$y, d$p, quiet = TRUE, direction = "<", levels = 0:1); data.table(curve = sprintf("%s, AUC %.2f", nm, as.numeric(r$auc)), fpr = 1 - r$specificities, tpr = r$sensitivities) }
  roc <- rbind(rc(en, "Pooled"), rbindlist(lapply(EXT, function(n) rc(en[cohort == n], n))))
  roc[, curve := factor(curve, levels = unique(curve))]
  ROCC <- setNames(c(ink = COL$ink, c(GSE57691 = COL$blue, GSE47472 = COL$teal, GSE183464 = COL$amber)[EXT]), levels(roc$curve))
  p5b <- ggplot(roc[order(curve, fpr, tpr)], aes(fpr, tpr, colour = curve)) +
    geom_abline(slope = 1, intercept = 0, linetype = "22", linewidth = 0.25, colour = "grey60") +
    geom_path(linewidth = 0.55) +
    scale_colour_manual(values = ROCC, name = "Elastic net, external") +
    coord_equal() + scale_x_continuous(expand = c(0.01, 0.01)) + scale_y_continuous(expand = c(0.01, 0.01)) +
    labs(title = NULL, x = "1 \u2212 specificity", y = "Sensitivity") +
    theme(legend.position = "inside", legend.position.inside = c(0.98, 0.03), legend.justification.inside = c(1, 0),
          legend.key.width = unit(3, "mm"), legend.key.height = unit(2.4, "mm"), legend.background = element_blank(),
          legend.title = element_text(size = BASE - 0.5), plot.margin = margin(3, 5, 3, 3))
  # 5c: SHAP values; right-hand numbers, elastic-net coefficients (Tier-1 genes in blue)
  F5C_LEG <- c(0.015, 0.02); sv <- sv0[cohort %in% EXT]
  g16 <- sv[, .(m = mean(abs(shap))), by = gene][order(-m)]$gene[1:16]; t1 <- ss0[match(g16, gene)]$in_Tier1_causal
  gl <- setNames(sprintf("<span style='color:%s'><i>%s</i></span>", ifelse(t1, COL$blue, COL$ink), g16), g16)
  s16 <- sv[gene %in% g16][, glab := factor(gl[gene], levels = rev(gl))]
  c16 <- ss0[gene %in% g16, .(glab = factor(gl[gene], levels = rev(gl)), lab = mns(sprintf("%+.2f", coef)))]
  p5c <- ggplot(s16, aes(shap, glab)) +
    geom_vline(xintercept = 0, linewidth = 0.25, colour = "grey55") +
    geom_quasirandom(aes(colour = pmax(pmin(expr_z, 2.5), -2.5)), size = 0.7, width = 0.34, stroke = 0, orientation = "y") +
    scale_colour_gradient2(low = DIVERGE["low"], mid = "#E6E6E6", high = DIVERGE["high"], midpoint = 0, limits = c(-2.5, 2.5),
                           breaks = c(-2, 0, 2), labels = num_lab, name = "Expression (z)") +
    scale_x_continuous(labels = num_lab, breaks = c(-1, -0.5, 0, 0.5, 1), limits = c(NA, max(s16$shap) * 1.28)) +
    geom_text(data = c16, aes(x = max(s16$shap) * 1.28, y = glab, label = lab), hjust = 1, size = pt2mm(5.2), colour = "grey30") +
    guides(colour = guide_colourbar(direction = "horizontal", title.position = "top", title.hjust = 0,
                                    theme = theme(legend.key.width = unit(13, "mm"), legend.key.height = unit(1.8, "mm")))) +
    labs(title = NULL, subtitle = NULL, x = "SHAP value (log-odds of AAA)", y = NULL) +
    theme(axis.text.y = ggtext::element_markdown(),
          legend.position = "inside", legend.position.inside = F5C_LEG, legend.justification.inside = c(0, 0),
          legend.background = element_blank(), plot.margin = margin(3, 4, 3, 3))
  # 5d: benchmarks (pooled external AUC, elastic net); grey band, 5th-95th percentile of 1,000 random gene sets
  b <- bm0[cohort == pooled]; r0 <- b[1]
  LB <- c(Full = "Candidate genes (101)", Tier1 = "Tier-1 GWAS genes (88)", Immune = "Immune genes only (13)", CXCL10 = "<i>CXCL10</i> alone",
          Fractions = "Cell fractions (11)", VSMC = "VSMC fraction alone")
  stopifnot(b[match(c("Full", "Tier1", "Immune"), set)]$n_features == c(101, 88, 13))
  RN <- "Random gene sets (101)"; lv <- c(LB, Random = RN)
  bd <- rbind(b[, .(set, auc, lo, hi)], data.table(set = "Random", auc = r0$rnd_median, lo = r0$rnd_q05, hi = r0$rnd_q95))
  bd[, lab := factor(lv[set], levels = rev(lv))][, typ := factor(fifelse(set == "Random", "Random genes", fifelse(set %in% c("Fractions", "VSMC"), "Cell composition", "Candidate genes")), levels = c("Candidate genes", "Cell composition", "Random genes"))]
  p5d <- ggplot(bd, aes(auc, lab, colour = typ)) +
    annotate("rect", xmin = r0$rnd_q05, xmax = r0$rnd_q95, ymin = -Inf, ymax = Inf, fill = "grey92") +
    geom_vline(xintercept = r0$rnd_median, linetype = "22", linewidth = 0.25, colour = "grey55") +
    geom_errorbar(aes(xmin = lo, xmax = hi), width = 0, linewidth = 0.5, orientation = "y") + geom_point(size = 1.8) +
    geom_text(aes(x = 1.09, label = sprintf("%.2f", auc)), size = pt2mm(BASE - 1), colour = COL$ink, hjust = 1) +
    scale_colour_manual(values = c("Candidate genes" = COL$blue, "Cell composition" = COL$amber, "Random genes" = "grey45"), name = NULL) +
    scale_x_continuous(limits = c(min(0.45, min(bd$lo) - 0.01), 1.09), breaks = c(0.5, 0.6, 0.7, 0.8, 0.9, 1), labels = num_lab, expand = expansion(mult = c(0.01, 0.02))) +
    labs(x = "Pooled external AUC", y = NULL) + guides(colour = guide_legend(nrow = 1)) +
    theme(axis.text.y = ggtext::element_markdown(), legend.position = "top", legend.justification.top = "right", legend.location = "plot", legend.box.spacing = unit(1, "pt"),
          legend.margin = margin(0, 0, 0, 0), legend.key.size = unit(2.4, "mm"), plot.margin = margin(3, 4, 3, 3))
  F5A <- c(112, 44); F5B <- c(54, 52); F5C <- c(82, 68); F5D <- c(84, 40)
  save_panels("Fig5", setNames(list(pn(p5d, F5D[1], F5D[2])), paste0("d", suf)))   # benchmark, with Fig5a-c from scripts 38/38b

  # ---- FigS8 ----
  th <- theme(plot.margin = margin(3, 4, 3, 3), legend.key.size = unit(2.4, "mm"), legend.margin = margin(0, 0, 0, 0), legend.box.spacing = unit(1, "pt"))
  # a: selection frequency in nested CV (250 training folds), 20 most often selected genes
  s20 <- sel[order(-freq)][1:20][, gene := factor(gene, levels = rev(gene))][, t := factor(fifelse(tier1, "Tier-1 GWAS gene", "Not GWAS-prioritized"), levels = c("Tier-1 GWAS gene", "Not GWAS-prioritized"))]
  s8a <- ggplot(s20, aes(freq, gene, fill = t, alpha = in_final)) + geom_col(width = 0.7) +
    scale_alpha_manual(values = c(`TRUE` = 1, `FALSE` = 0.4), guide = "none") + scale_fill_manual(values = c("Tier-1 GWAS gene" = COL$blue, "Not GWAS-prioritized" = COL$red), name = NULL) +
    scale_x_continuous(labels = percent, limits = c(0, 1), expand = expansion(mult = c(0, 0.03))) + labs(x = "Selected in training folds", y = NULL) + th +
    theme(axis.text.y = element_text(face = "italic"), legend.position = "inside", legend.position.inside = c(0.98, 0.02), legend.justification.inside = c(1, 0))
  # b: elastic net vs XGBoost importance
  xv <- xv0[cohort %in% EXT]; xg <- xv[, .(xg = mean(abs(shap)), dir = if (sd(shap) > 0) cor(expr_z, shap) else NA_real_), by = gene]
  shb <- merge(sv[, .(en = mean(abs(shap))), by = gene], xg, by = "gene"); stopifnot(nrow(shb) == 9)
  shb[, t := factor(fifelse(ss0[match(shb$gene, gene)]$in_Tier1_causal, "Tier-1 GWAS gene", "Not GWAS-prioritized"), levels = c("Tier-1 GWAS gene", "Not GWAS-prioritized"))]
  ct <- suppressWarnings(cor.test(shb$en, shb$xg, method = "spearman"))
  S <- list(a = c(60, 66), b = c(58, 66), c = c(60, 66), d = c(84, 56), e = c(56, 56), f = c(183, 40))
  s8b <- ggplot(shb, aes(en, xg)) + geom_point(aes(fill = t), shape = 21, size = 1.8, colour = "white", stroke = 0.25) +
    scale_fill_manual(values = c("Tier-1 GWAS gene" = COL$blue, "Not GWAS-prioritized" = COL$red), name = NULL) +
    annotate(ggtext::GeomRichText, x = -Inf, y = Inf, hjust = 0, vjust = 1, label.colour = NA, fill = NA, label.padding = unit(c(2, 2, 2, 2), "pt"),
             label = sprintf("Spearman ρ = %.2f<br>%s; %d genes", ct$estimate, p_md(ct$p.value), nrow(shb)), size = pt2mm(BASE - 1), family = FONT, colour = COL$ink) +
    scale_y_continuous(expand = expansion(mult = c(0.12, 0.05)), labels = num_lab) + scale_x_continuous(labels = num_lab) + labs(x = "Elastic net mean |SHAP|", y = "XGBoost mean |SHAP|") + th +
    theme(legend.position = "inside", legend.position.inside = c(0.02, 0.80), legend.justification.inside = c(0, 1))
  s8b <- s8b + geom_text(data = shb[gene == "DAB2IP"], aes(label = gene), hjust = 0.25, nudge_y = -0.032, size = pt2mm(5), fontface = "italic", colour = COL$ink)
  s8b <- leader_labels(s8b, shb[gene != "DAB2IP", .(x = en, y = xg, label = gene)], S$b[1], S$b[2], size_pt = 5, fontface = "italic", avoid = list(c(0, 0.6, 0.66, 1)))
  # c: XGBoost importance, training vs external
  xg$tr <- xs0$mean_abs_shap_tr[match(xg$gene, xs0$gene)]; stopifnot(!anyNA(xg$tr))
  s8c <- ggplot(xg[order(xg)], aes(tr, xg)) + geom_abline(slope = 1, intercept = 0, linetype = "22", linewidth = 0.25, colour = "grey50") +
    geom_point(aes(fill = dir), shape = 21, size = 1.8, colour = "white", stroke = 0.25) +
    scale_fill_gradient2(low = DIVERGE["low"], mid = "#E6E6E6", high = DIVERGE["high"], limits = c(-1, 1), breaks = c(-1, 0, 1), labels = num_lab, na.value = "grey60", name = "Expression\u2013SHAP r") +
    guides(fill = guide_colourbar(direction = "horizontal", title.position = "top", title.hjust = 0, theme = theme(legend.key.width = unit(12, "mm"), legend.key.height = unit(1.8, "mm")))) +
    scale_y_continuous(labels = num_lab) + scale_x_continuous(labels = num_lab) + labs(x = "XGBoost mean |SHAP|, training", y = "XGBoost mean |SHAP|, external") + th +
    theme(legend.position = "inside", legend.position.inside = c(0.05, 0.98), legend.justification.inside = c(0, 1))
  s8c <- leader_labels(s8c, xg[xg > 0.1, .(x = tr, y = xg, label = gene)], S$c[1], S$c[2], size_pt = 5, fontface = "italic", avoid = list(c(0, 0.72, 0.5, 1)))
  # d: normalization of the external cohorts
  NM <- c(within_cohort_z = "Within-cohort z\n(main analysis)", training_params = "Training-set\nmean and SD", sample_rank = "Within-sample\nranks")
  nr <- nr0[cohort %in% c(EXT, pooled)][, cl := factor(fifelse(cohort == pooled, "Pooled", cohort), levels = c(EXT, "Pooled"))]
  nr[, `:=`(m = factor(MODN[model], levels = rev(MODN)), n = factor(NM[norm], levels = NM))]
  s8d <- ggplot(nr, aes(cl, m, fill = pmax(auc, 0.5))) + geom_tile(colour = "white", linewidth = 0.4) + geom_text(aes(label = sprintf("%.2f", auc), colour = auc > 0.82), size = pt2mm(BASE - 1)) +
    facet_wrap(~ n, nrow = 1) + scale_colour_manual(values = c(`TRUE` = "white", `FALSE` = COL$ink), guide = "none") +
    scale_fill_gradientn(colours = sequential_hcl(9, "Blues 3", rev = TRUE), limits = c(0.5, 1), breaks = c(0.5, 0.75, 1), labels = c("\u2264 0.5", "0.75", "1"), name = "AUC") +
    guides(fill = guide_colourbar(direction = "horizontal", title.position = "left", title.vjust = 0.9, theme = theme(legend.key.width = unit(14, "mm"), legend.key.height = unit(1.6, "mm")))) +
    scale_x_discrete(expand = c(0, 0)) + scale_y_discrete(expand = c(0, 0)) + labs(x = NULL, y = NULL) + th +
    theme(axis.line = element_blank(), axis.ticks = element_blank(), axis.text.x = element_text(angle = 40, hjust = 1), strip.text = element_text(size = BASE - 0.5, lineheight = 0.95),
          legend.position = "bottom", legend.justification.bottom = "left", legend.location = "plot")
  # e: calibration of the elastic net (quintiles of predicted probability, exact 95% CI)
  qb <- function(y, p, k = 5) { o <- data.table(y, p)[order(p)][, q := ceiling(seq_len(.N) / .N * k)]; o[, { b <- binom.test(sum(y), .N)$conf.int; .(x = mean(p), o = mean(y), lo = b[1], hi = b[2]) }, by = q] }
  CLB <- c("Nested CV, GSE232911", "Pooled external"); ca <- rbind(qb(oof$y, oof$ElasticNet)[, s := CLB[1]], qb(en$y, en$p)[, s := CLB[2]]); ce <- cl0[model == "ElasticNet" & cohort == pooled]
  s8e <- ggplot(ca, aes(x, o, colour = factor(s, CLB))) + geom_abline(slope = 1, intercept = 0, linetype = "22", linewidth = 0.25, colour = "grey55") +
    geom_errorbar(aes(ymin = lo, ymax = hi), width = 0, linewidth = 0.35) + geom_line(linewidth = 0.35) + geom_point(size = 1.4) +
    annotate("text", x = 0.02, y = 0.985, hjust = 0, vjust = 1, lineheight = 1, size = pt2mm(BASE - 1), colour = COL$ink,
             label = mns(sprintf("External: slope %.2f,\nintercept %.2f, Brier %.2f", ce$slope, ce$citl, ce$brier))) +
    scale_colour_manual(values = setNames(c("grey50", COL$red), CLB), name = NULL) + scale_x_continuous(limits = c(0, 1), labels = num_lab) + scale_y_continuous(limits = c(0, 1), labels = num_lab) +
    labs(x = "Predicted probability of AAA", y = "Observed proportion of AAA") + guides(colour = guide_legend(nrow = 1)) + th + theme(legend.position = "top", legend.justification.top = "left", legend.location = "plot")
  # f: sensitivity and specificity at the threshold fixed in training; PR-AUC for either class
  t2 <- th0[cohort == pooled & threshold_type != "0.5"]; c2 <- cl0[cohort == pooled]; pr <- c2$prevalence[1]
  FN <- c("Sensitivity (AAA)", "Specificity (control)", "PR-AUC, AAA", "PR-AUC, control")
  fd <- rbind(t2[, .(model, v = sens, lo = sens_lo, hi = sens_hi, f = FN[1])], t2[, .(model, v = spec, lo = spec_lo, hi = spec_hi, f = FN[2])],
              c2[, .(model, v = ap_AAA, lo = ap_AAA_lo, hi = ap_AAA_hi, f = FN[3])], c2[, .(model, v = ap_ctrl, lo = ap_ctrl_lo, hi = ap_ctrl_hi, f = FN[4])])
  fd[, `:=`(f = factor(f, FN), m = factor(MODN[model], levels = rev(MODN)))]; bl <- data.table(f = factor(FN[3:4], FN), x = c(pr, 1 - pr))
  s8f <- ggplot(fd, aes(v, m, colour = m)) + geom_vline(data = bl, aes(xintercept = x), linetype = "22", linewidth = 0.25, colour = "grey55") +
    geom_errorbar(aes(xmin = lo, xmax = hi), width = 0, linewidth = 0.45, orientation = "y") + geom_point(size = 1.6) + geom_text(aes(x = 1.17, label = sprintf("%.2f", v)), hjust = 1, size = pt2mm(BASE - 1), colour = COL$ink) +
    facet_wrap(~ f, nrow = 1) + scale_colour_manual(values = MOD, guide = "none") + scale_x_continuous(limits = c(0, 1.17), breaks = c(0, 0.5, 1), labels = num_lab, expand = expansion(mult = c(0.02, 0.02))) +
    labs(x = "Pooled external samples (95% CI)", y = NULL) + th + theme(panel.spacing.x = unit(3, "mm"), strip.text = element_text(size = BASE - 0.5))
  # FigS8 (Fig. S5 in the text): a AUC, b ROC, c SHAP, d selection frequency, e normalization, f calibration, g thresholds and PR-AUC; s8b and s8c (XGBoost SHAP) are no longer shown
  L <- list(pn(p5a, F5A[1], F5A[2], nobox = 1), pn(p5b, F5B[1], F5B[2]), pn(p5c, F5C[1], F5C[2]), pn(s8a, S$a[1], S$a[2]), pn(s8d, S$d[1], S$d[2]), pn(s8e, S$e[1], S$e[2]), pn(s8f, S$f[1], S$f[2])); names(L) <- paste0(letters[1:7], suf); save_panels("FigS8", L)
  cat(tag, "genes shown:", g16, "\n rho", round(ct$estimate, 3), "P", signif(ct$p.value, 3), "\n"); invisible(NULL)
}
make(c("GSE57691", "GSE47472", "GSE183464"), "", "Pooled_all3")
