#!/usr/bin/env Rscript
# 19_cns_supplementary.R — Supplementary Figs S1–S8 (all from existing results/*.csv; no new models fitted
# except descriptive statistics written on the panels).
source("__AAA_ROOT__/AAA_Q1_multiomics/scripts/15_cns_theme.R")
nice <- function(x) gsub("_", " ", x)

# ---------------- S1 murine qPCR (restyled; numbering kept as cited in manuscript) ----------------
# Relative mRNA level = 2^(−ΔΔCt): 18S-normalized, technical duplicates averaged, relative to the mean control ΔCt (script 07).
# Statistics are computed on the log2 scale (−ΔΔCt): Spearman trend over days, BH across the 7 genes.
ql <- rd("05_murine_qpcr_animal_level_clean.csv"); qs <- rd("05_murine_qpcr_animal_stats_clean.csv")
stopifnot(max(abs(ql$rel_expr - 2^ql$neg_ddCt)) < 1e-9)
tp <- c("Control", "D3", "D7", "D14", "D28")
GO <- c("Gzma", "Ccl5", "Gzmk", "Tent5c (Fam46c)", "Ccl4", "Cemip2 (Tmem2)", "Txk")          # order of the user's reference panel, then the rest
stopifnot(setequal(GO, unique(ql$gene)))
ql[, `:=`(timepoint = factor(timepoint, levels = tp), gene = factor(gene, levels = GO))]
qm <- ql[, .(m = mean(rel_expr), se = sd(rel_expr) / sqrt(.N), n = .N), by = .(gene, timepoint)]
qs[, gene := factor(gene, levels = GO)]
xl <- setNames(qs[, sprintf("<i>%s</i><br>ρ = %.2f<br>FDR = %.2f", gene, trend_rho, fdr_trend)], as.character(qs$gene))   # x labels carry the trend test
TPC <- setNames(c("#BDBDBD", sequential_hcl(5, "Reds 3", rev = TRUE)[2:5]), tp)
DG <- position_dodge(width = 0.82)
s1 <- ggplot(qm, aes(gene, m, fill = timepoint)) +
  geom_hline(yintercept = 1, linewidth = 0.25, linetype = "22", colour = "grey55") +
  geom_col(position = DG, width = 0.78) +
  geom_errorbar(aes(ymin = m - se, ymax = m + se), position = DG, width = 0.35, linewidth = 0.3, colour = COL$ink) +
  geom_point(data = ql, aes(y = rel_expr, group = timepoint), position = position_jitterdodge(jitter.width = 0.25, dodge.width = 0.82, seed = 1),
             shape = 21, size = 0.9, stroke = 0.25, fill = "white", colour = COL$ink) +
  scale_fill_manual(values = TPC, name = NULL) +   # key title removed (user); infusion day explained in the legend
  scale_x_discrete(labels = xl) + scale_y_continuous(expand = expansion(mult = c(0, 0.04)), limits = c(0, NA)) +
  labs(title = NULL, subtitle = NULL, x = NULL, y = "Relative mRNA level") +
  theme(axis.text.x = ggtext::element_markdown(size = BASE - 0.5, lineheight = 1.15),
        legend.position = "inside", legend.position.inside = c(0.995, 0.995), legend.justification.inside = c(1, 1),   # top-right (user's arrow)
        legend.direction = "horizontal", legend.key.size = unit(2.4, "mm"),
        legend.background = element_blank(), plot.margin = margin(3, 4, 3, 3))
S1A <- c(150, 62)   # panel size (mm)
save_fig(s1, "FigS1_murine_qPCR", S1A[1], S1A[2])
save_panels("FigS1", list(a = pn(s1, S1A[1], S1A[2])))

# ---------------- S2 MR robustness ----------------
mr <- rd("02_MR_731_immunophenotypes_FinnGenR12_AAA_rigorous.csv")
mr[, st := gsub(" Absolute Count", " (AC)", trait)]
exp_p <- -log10(ppoints(nrow(mr))); obs_p <- sort(-log10(mr$pval), decreasing = TRUE)
lam <- median(qchisq(mr$pval, 1, lower.tail = FALSE)) / qchisq(0.5, 1)
s2a <- ggplot(data.table(e = exp_p, o = obs_p), aes(e, o)) +
  geom_abline(slope = 1, intercept = 0, linetype = "22", linewidth = 0.25, colour = "grey50") +
  geom_point(size = 0.6, colour = COL$ink, stroke = 0) +
  annotate("text", x = 0, y = max(obs_p), hjust = 0, vjust = 1, label = sprintf("λ = %.2f; %d traits", lam, nrow(mr)), size = pt2mm(5.6)) +
  labs(title = "Q–Q plot of MR P values", subtitle = "Traits are correlated; λ is descriptive", x = paste("Expected", NEGLOGP), y = paste("Observed", NEGLOGP)) + md_x + md_y
s2b <- ggplot(mr, aes(mean_F)) +
  geom_histogram(bins = 40, fill = COL$blue, colour = "white", linewidth = 0.1) +
  geom_vline(xintercept = 10, linetype = "22", linewidth = 0.3, colour = COL$red) +
  scale_x_log10() +
  labs(title = "Instrument strength", subtitle = sprintf("Mean F per trait; min = %.1f", min(mr$mean_F)), x = "Mean F statistic (log scale)", y = "Traits")
# Panel version (as hand-edited): title and subtitle inside the panel, top right, left-aligned block 3 pt from the border.
# Widths are measured at draw time, each line with its own font, so both lines start at exactly the same x.
makeContent.tr_title <- function(x) {
  w  <- max(grid::convertWidth(grid::grobWidth(x$t1), "pt", TRUE), grid::convertWidth(grid::grobWidth(x$t2), "pt", TRUE))
  x0 <- grid::unit(1, "npc") - grid::unit(3 + w, "pt")
  grid::setChildren(x, grid::gList(
    grid::editGrob(x$t1, x = x0, y = grid::unit(1, "npc") - grid::unit(5.2, "pt"), just = c("left", "top")),
    grid::editGrob(x$t2, x = x0, y = grid::unit(1, "npc") - grid::unit(13.8, "pt"), just = c("left", "top"))))
}
s2b_in <- s2b + annotation_custom(grid::gTree(cl = "tr_title",
  t1 = grid::textGrob("Instrument strength", gp = grid::gpar(fontsize = BASE + 0.5, fontface = "bold", fontfamily = FONT, col = COL$ink)),
  t2 = grid::textGrob(sprintf("Mean F per trait; min = %.1f", min(mr$mean_F)), gp = grid::gpar(fontsize = BASE - 0.5, fontfamily = FONT, col = "grey35")))) +
  labs(title = " ", subtitle = " ")
m3 <- mr[nsnp >= 3 & pval < 0.05][order(pval)]
mm <- rbind(m3[, .(st, method = "IVW", b = beta, lo = beta - 1.96 * se, hi = beta + 1.96 * se)],
            m3[!is.na(wm_beta), .(st, method = "Weighted median", b = wm_beta, lo = NA_real_, hi = NA_real_)],
            m3[!is.na(egger_beta), .(st, method = "MR-Egger", b = egger_beta, lo = NA_real_, hi = NA_real_)])
mm[, st := factor(st, levels = rev(unique(m3$st)))]
METH <- c("IVW" = COL$ink, "Weighted median" = COL$teal, "MR-Egger" = COL$amber)
s2c <- ggplot(mm, aes(b, st, colour = method)) +
  geom_vline(xintercept = 0, linewidth = 0.25, colour = "grey55") +
  geom_errorbar(aes(xmin = lo, xmax = hi), width = 0, linewidth = 0.35, orientation = "y", na.rm = TRUE) +
  geom_point(aes(shape = method), size = 1.3, position = position_dodge(width = 0.5)) +
  scale_colour_manual(values = METH, name = NULL) + scale_shape_manual(values = c(15, 17, 16), name = NULL) +
  labs(title = "Estimator agreement", subtitle = sprintf("Traits with ≥3 SNPs and IVW P < 0.05 (n = %d)", nrow(m3)),
       x = "β (log OR per s.d.)", y = NULL) +
  theme(legend.position = "bottom")
# panel version: legend moved to the top, right-aligned over the forest panel (in the title rows)
s2c_top <- s2c + theme(legend.position = "inside", legend.position.inside = c(1, 1), legend.justification = c(1, 0),
                       legend.direction = "horizontal", legend.margin = margin(b = 1.5), legend.key.spacing.x = unit(1.5, "mm"))
mh <- mr[nsnp >= 3]
s2d <- ggplot(mh, aes(-log10(Q_pval), -log10(egger_int_p))) +
  geom_hline(yintercept = -log10(0.05), linetype = "22", linewidth = 0.25, colour = COL$red) +
  geom_vline(xintercept = -log10(0.05), linetype = "22", linewidth = 0.25, colour = COL$red) +
  geom_point(aes(colour = pval < 0.05), size = 0.9, stroke = 0, alpha = 0.85) +
  scale_colour_manual(values = c(`TRUE` = COL$red, `FALSE` = "#BDBDBD"), labels = c("IVW P ≥ 0.05", "IVW P < 0.05"), name = NULL) +
  labs(title = "Heterogeneity and pleiotropy", subtitle = sprintf("Traits with ≥3 SNPs (n = %d); dashed, P = 0.05", nrow(mh)),
       x = paste("Cochran Q", NEGLOGP), y = paste("Egger intercept", NEGLOGP)) + md_x + md_y +
  theme(legend.position = "bottom")
# panel version (smaller, same font sizes): no title rows; subtitle inside, below the dashed P = 0.05 line on the right;
# legend inside, bottom right
s2d_in <- s2d + labs(title = NULL, subtitle = NULL) +
  annotate("text", x = max(-log10(mh$Q_pval)), y = -log10(0.05) - 0.04, hjust = 1, vjust = 1,
           label = sprintf("Traits with ≥3 SNPs (n = %d)\ndashed, P = 0.05", nrow(mh)), size = pt2mm(BASE - 0.5), colour = "grey35",
           lineheight = 0.95) +
  theme(legend.position = "inside", legend.position.inside = c(0.99, 0.015), legend.justification = c(1, 0),
        legend.direction = "vertical", legend.background = element_blank(), legend.key.spacing.y = unit(0.3, "mm"))
save_fig((free(s2a) | s2b) / (free(s2c) | s2d) + plot_layout(heights = c(0.8, 1)) + plot_annotation(tag_levels = "a"), "FigS2_MR_robustness", 183, 150)
save_panels("FigS2", list(a = pn(s2a + theme(aspect.ratio = 1) + labs(title = " ", subtitle = " "), 64, 68), b = pn(s2b_in, 64, 68), c = pn(s2c_top, 92, 86), d = pn(s2d_in, 70, 62)))

# ---------------- S3 colocalization landscape ----------------
co <- rd("01_OT_AAA_QTL_colocalisations.csv")
l2g <- rd("01_OT_AAA_L2G_predictions.csv")
gw <- c(GCST90432152 = "AAAgen", GCST90475994 = "MVP", GCST90399673 = "GBMI", FINNGEN_R12_I9_ABAORTANEUR = "FinnGen R12")
co[, study := factor(gw[gwas_studyId], levels = gw)]
hc <- co[h4 >= 0.75]
s3a <- ggplot(hc[, .N, by = .(study, qtl_type)], aes(N, study, fill = qtl_type)) +
  geom_col(width = 0.65, colour = "white", linewidth = 0.15) +
  scale_fill_manual(values = c(eqtl = COL$blue, pqtl = COL$purple, sqtl = COL$amber, sceqtl = COL$teal),
                    labels = c(eqtl = "eQTL", pqtl = "pQTL", sqtl = "sQTL", sceqtl = "sc-eQTL"), name = NULL) +
  scale_x_continuous(expand = expansion(mult = c(0, 0.04))) +
  labs(title = "Colocalizations by GWAS", subtitle = sprintf("PP.H4 ≥ 0.75; %d gene–QTL pairs", nrow(hc)), x = "Colocalizations", y = NULL) +
  theme(legend.position = "bottom")
tp12 <- hc[, .N, by = qtl_project][order(-N)][1:12][, qtl_project := factor(qtl_project, levels = rev(qtl_project))]
s3b <- ggplot(tp12, aes(N, qtl_project)) + geom_col(width = 0.65, fill = "#5E5E5E") +
  geom_text(aes(label = N), hjust = -0.2, size = pt2mm(5)) + scale_x_continuous(expand = expansion(mult = c(0, 0.12))) +
  labs(title = "QTL resources", subtitle = "Top 12 by colocalization count", x = "Colocalizations", y = NULL)
s3c <- ggplot(co, aes(h4)) + geom_histogram(bins = 40, fill = COL$blue, colour = "white", linewidth = 0.1) +
  geom_vline(xintercept = 0.75, linetype = "22", linewidth = 0.3, colour = COL$red) +
  labs(title = "Posterior of shared causal variant", subtitle = sprintf("All %d tested pairs", nrow(co)), x = "PP.H4", y = "Pairs")
l2g[, study := factor(gw[studyId], levels = gw)]
# violin (distribution) + beeswarm coloured by the 0.5 threshold; per-study n and share >= 0.5 on the panel
l2d <- l2g[!is.na(study)][, hi := factor(l2g_score >= 0.5, c(FALSE, TRUE), c("L2G < 0.5", "L2G \u2265 0.5"))]
l2s <- l2d[, .(n = .N, loci = uniqueN(studyLocusId), k = sum(l2g_score >= 0.5)), by = study]
l2s[, xl := sprintf("%s<br><span style='font-size:5.5pt;color:#737373'>%d genes, %d loci</span>", study, n, loci)]
l2d[, study := factor(study, levels = levels(study), labels = l2s[order(study), xl])]
l2s[, study := factor(xl, levels = l2s[order(study), xl])]
s3d <- ggplot(l2d, aes(study, l2g_score)) +
  annotate("rect", xmin = -Inf, xmax = Inf, ymin = 0.5, ymax = 1.02, fill = COL$red, alpha = 0.05) +
  geom_hline(yintercept = 0.5, linetype = "22", linewidth = 0.3, colour = COL$red) +
  geom_violin(fill = "grey93", colour = "grey75", linewidth = 0.2, scale = "width", width = 0.8, trim = TRUE) +
  geom_quasirandom(aes(colour = hi), size = 0.7, width = 0.28, alpha = 0.85, stroke = 0) +
  stat_summary(fun = median, fun.min = median, fun.max = median, geom = "errorbar", width = 0.45, linewidth = 0.45, colour = COL$ink) +
  geom_text(data = l2s, aes(y = 1.09, label = sprintf("%d (%.0f%%)", k, 100 * k / n)), size = pt2mm(BASE - 1),
            colour = COL$red, fontface = "bold") +
  scale_colour_manual(values = c("grey55", COL$red), guide = "none") +
  scale_y_continuous(limits = c(0, 1.14), breaks = seq(0, 1, 0.25), expand = c(0.01, 0)) +
  labs(title = "Locus-to-gene scores", subtitle = "Red, L2G \u2265 0.5 (number and % on top); bar, median",
       x = NULL, y = "L2G score") +
  theme(axis.text.x = ggtext::element_markdown(lineheight = 1.15, size = BASE - 0.5, colour = COL$ink), axis.ticks.x = element_blank())
save_fig((free(s3a) | s3b) / (free(s3c) | s3d) + plot_annotation(tag_levels = "a"), "FigS3_coloc_landscape", 183, 140)
save_panels("FigS3", list(a = pn(s3a, 90, 72), b = pn(s3b, 92, 72), c = pn(s3c, 90, 72), d = pn(s3d, 92, 72)))

# ---------------- S4 scDRS full results ----------------
sg <- rd("02_scDRS_dual_cohort_celltype_enrichment.csv"); sc <- rd("02_scDRS_dual_cohort_cell_scores.csv.gz")
gsl <- c(MultiGWAS_AAAgen_L2G_Coloc = "Multi-GWAS set", FinnGenR12_ACAT_Top1000 = "FinnGen ACAT top 1,000")
sg[, gs := factor(gsl[geneset], levels = gsl)][, Cohort := fifelse(cohort == "discovery", "Discovery", "Validation")]
ordc <- sg[geneset == "MultiGWAS_AAAgen_L2G_Coloc", .(m = mean(mc_z)), by = ct][order(m)]$ct
sg[, ct := factor(ct, levels = ordc)]
S4A_W <- 88; S4A_H <- 110; S4A_KEY <- 3; S4A_LEG <- c(-0.41, -0.012)   # FigS4a panel size (mm), colour-bar key height, legend anchor (panel npc)
s4a <- ggplot(sg, aes(Cohort, ct, fill = mc_z)) +
  geom_tile(colour = "white", linewidth = 0.3) +
  geom_text(aes(label = paste0(sprintf("%.1f", mc_z), stars(mc_fdr))), size = pt2mm(6)) +
  facet_wrap(~ gs, nrow = 1, labeller = as_labeller(c("Multi-GWAS set" = "Multi-GWAS\ngene set", "FinnGen ACAT top 1,000" = "FinnGen ACAT\ntop 1,000"))) +   # 2-line strips fit the larger font
  scale_fill_gradient2(low = DIVERGE["low"], mid = DIVERGE["mid"], high = DIVERGE["high"], limits = c(-6, 6), oob = squish, name = "MC z") +
  scale_x_discrete(expand = c(0, 0)) + scale_y_discrete(expand = c(0, 0)) +
  labs(title = NULL, subtitle = NULL, x = NULL, y = NULL) +   # title/subtitle removed by the user (stars defined in the legend)
  # larger text (user request); colour bar in the lower-left corner, left of the short bottom labels (user's hand edit)
  theme(axis.line = element_blank(), axis.ticks = element_blank(),
        axis.text = element_text(size = 7, colour = COL$ink), strip.text = element_text(size = 7.5, face = "bold", lineheight = 0.95),
        legend.title = element_text(size = 7), legend.text = element_text(size = 6.5),
        legend.key.height = unit(S4A_KEY, "mm"), legend.key.width = unit(1.8, "mm"),
        legend.position = "inside", legend.position.inside = S4A_LEG, legend.justification = c(0, 0),
        legend.background = element_blank())
gw2 <- dcast(sg, ct + Cohort ~ geneset, value.var = "mc_z")
rr <- gw2[, .(r = cor(MultiGWAS_AAAgen_L2G_Coloc, FinnGenR12_ACAT_Top1000, use = "complete.obs")), by = Cohort]
S4B_W <- 64; S4B_H <- 60   # FigS4b panel size (mm), shrunk at the user's request, fonts unchanged
S4B_TX <- 1; S4B_TY <- 55.5; S4B_LR <- 9.2; S4B_LB <- 7.6   # header / legend offsets from the panel's lower-right corner (pt)
s4b <- ggplot(gw2, aes(MultiGWAS_AAAgen_L2G_Coloc, FinnGenR12_ACAT_Top1000)) +
  geom_hline(yintercept = 0, linewidth = 0.25, colour = "grey60") + geom_vline(xintercept = 0, linewidth = 0.25, colour = "grey60") +
  geom_point(aes(fill = lineage_of(as.character(ct)), shape = Cohort), size = 1.8, colour = "white", stroke = 0.25) +
  scale_fill_manual(values = LINEAGE, name = NULL) + scale_shape_manual(values = c(Discovery = 21, Validation = 24), name = NULL) +
  annotate("text", x = -Inf, y = Inf, hjust = -0.05, vjust = 1.2, size = pt2mm(5.4),
           label = paste(sprintf("%s r = %.2f", rr$Cohort, rr$r), collapse = "\n")) +
  labs(title = NULL, x = "z, multi-GWAS set", y = "z, FinnGen ACAT set") +
  guides(fill = guide_legend(order = 1, override.aes = list(shape = 21, size = 2)), shape = guide_legend(order = 2, override.aes = list(fill = "grey40", size = 2))) +
  # user's hand edit: title moved into the lower-right corner as a header above the legend, both inside the panel
  annotation_custom(grid::textGrob("Agreement between gene sets", x = unit(1, "npc") - unit(S4B_TX, "pt"), y = unit(S4B_TY, "pt"),
                                   hjust = 1, vjust = 0, gp = grid::gpar(fontsize = 7, fontface = "bold", col = COL$ink))) +
  theme(legend.position = "inside", legend.position.inside = c(1, 0), legend.justification = c(1, 0),
        legend.box.margin = margin(0, S4B_LR, S4B_LB, 0), legend.background = element_blank())
pp <- sc[, .(med = median(scdrs_norm), n = .N), by = .(geneset, cohort, patient, ct)][n >= 10]
pp[, lin := lineage_of(ct)][, gs := factor(gsl[geneset], levels = gsl)]
pl <- pp[, .(med = median(med)), by = .(gs, cohort, patient, lin)]
pl[, lin := factor(lin, levels = names(LINEAGE))][, Cohort := fifelse(cohort == "discovery", "Discovery", "Validation")]
# user's hand edit: no title/subtitle; gene-set label and a cohort key inside each panel's top-right corner (pt offsets)
S4C_W <- 96; S4C_H <- 62; S4C_FS <- 7.5; S4C_KFS <- 6.5   # panel size (mm); label / key font sizes (pt), enlarged at the user's request
s4c_key <- local({
  gp_t <- grid::gpar(fontsize = S4C_KFS, fontfamily = FONT, col = COL$ink)
  tx <- 2.8 + 28.6 * S4C_KFS / 6.5   # text block flush with the label's right edge ("Validation" is 28.6 pt wide at 6.5 pt Arial)
  y1 <- 4.1 + S4C_FS * 1.05 + S4C_KFS * 1.05; y2 <- y1 + S4C_KFS * 1.75     # row centres below the panel top
  pt <- function(sh, y) grid::pointsGrob(x = unit(1, "npc") - unit(tx + 6.9, "pt"), y = unit(1, "npc") - unit(y, "pt"), pch = sh,
                                         gp = grid::gpar(col = COL$ink, fill = COL$ink, fontsize = 0.9 * .pt + 0.3 * .stroke / 2, lwd = 0.3 * .stroke / 2))
  tt <- function(s, y) grid::textGrob(s, x = unit(1, "npc") - unit(tx, "pt"), y = unit(1, "npc") - unit(y, "pt"), hjust = 0, vjust = 0.5, gp = gp_t)
  grid::gTree(children = grid::gList(pt(16, y1), tt("Discovery", y1), pt(2, y2), tt("Validation", y2)))
})
s4c <- ggplot(pl, aes(lin, med)) +
  geom_hline(yintercept = 0, linewidth = 0.25, colour = "grey55") +
  geom_boxplot(aes(fill = lin), outlier.shape = NA, width = 0.55, linewidth = 0.25, alpha = 0.8) +
  geom_quasirandom(aes(shape = Cohort), size = 0.9, width = 0.15, stroke = 0.3) +
  ggtext::geom_richtext(data = data.frame(gs = factor(gsl, levels = gsl)), aes(x = Inf, y = Inf, label = paste0("<b>", gs, "</b>")),
                        inherit.aes = FALSE, hjust = 1, vjust = 1, family = FONT, size = pt2mm(S4C_FS), colour = COL$ink,
                        fill = NA, label.colour = NA, label.padding = unit(c(4.1, 2.8, 0, 0), "pt"), label.r = unit(0, "pt")) +
  annotation_custom(s4c_key) +
  facet_wrap(~ gs, nrow = 1) +
  scale_fill_manual(values = LINEAGE, guide = "none") + scale_shape_manual(values = c(Discovery = 16, Validation = 2), guide = "none") +
  scale_y_continuous(breaks = c(-2, 0, 2, 4), expand = expansion(mult = c(0.05, 0.14))) +   # headroom: the y = 4 stromal outlier stays clear of the in-panel label
  labs(title = NULL, subtitle = NULL, x = NULL, y = "Median normalized score") +
  theme(axis.text.x = element_text(angle = 35, hjust = 1, size = 7, colour = COL$ink), axis.text.y = element_text(size = 7, colour = COL$ink),
        axis.title.y = element_text(size = 7.5), strip.text = element_blank(), strip.background = element_blank())
save_fig((s4a | (s4b / s4c)) + plot_layout(widths = c(1, 1.1)) + plot_annotation(tag_levels = "a"), "FigS4_scDRS_full", 183, 165)
save_panels("FigS4", list(a = pn(s4a, S4A_W, S4A_H), b = pn(s4b, S4B_W, S4B_H), c = pn(s4c, S4C_W, S4C_H)))

# ---------------- S5 immunometabolism robustness ----------------
cs <- rd("03_macrophage_metab_pheno_dual_cohort_summary.csv")
# S5a uses the depth-adjusted pseudobulk rho (script 27): unadjusted pseudobulk rho is positive for 98% of pairs (Table S2 notes)
s2f <- rd("03_macrophage_metab_pheno_S2_full.csv")
pb <- s2f[, .(Cohort = tools::toTitleCase(cohort), adj = rho_partial_depth, pb = rho_pb_depth)]
stopifnot(nrow(pb) == 196, !anyNA(pb$pb))
S5A <- c(88, 62); S5B <- c(64, 64); S5C <- c(90, 103.5); S5C_LEG <- c(-0.3153, -0.0150)   # panel sizes (mm); fonts as in the other CNS panels
# --- S5a: cell-level vs depth-adjusted pseudobulk coupling (no title; cohort-coloured stats in panel; same point style as Fig. 3a) ---
rpb <- pb[, .(r = cor(adj, pb, method = "spearman"), n = .N), by = Cohort]
rpb[, label := sprintf("<span style='color:%s'>Spearman r = %.2f</span><br>%d pairs", COHORT[Cohort], r, n)]
s5a <- ggplot(pb, aes(adj, pb)) +
  geom_hline(yintercept = 0, linewidth = 0.25, colour = "grey80") + geom_vline(xintercept = 0, linewidth = 0.25, colour = "grey80") +
  geom_point(aes(fill = Cohort, shape = Cohort), size = 1.35, colour = "white", stroke = 0.2, alpha = 0.92) +
  ggtext::geom_richtext(data = rpb, aes(x = -Inf, y = Inf, label = label), inherit.aes = FALSE, hjust = 0, vjust = 1,
                        family = FONT, size = pt2mm(5.6), colour = COL$ink, lineheight = 1.1, fill = NA, label.colour = NA,
                        label.padding = unit(3, "pt")) +
  facet_wrap(~ Cohort) +
  scale_fill_manual(values = COHORT, guide = "none") + scale_shape_manual(values = c(Discovery = 21, Validation = 24), guide = "none") +
  scale_y_continuous(expand = expansion(mult = c(0.05, 0.16))) +
  labs(title = NULL, subtitle = NULL, x = "Depth-adjusted partial ρ (single cells)", y = "Depth-adjusted pseudobulk ρ\n(patient × cell type)")
# --- S5b: cross-cohort replication (square, y = x, P with a real superscript) ---
rdv <- cor.test(cs$adj_disc, cs$adj_val)
s5b <- ggplot(cs, aes(adj_disc, adj_val)) +
  geom_hline(yintercept = 0, linewidth = 0.25, colour = "grey80") + geom_vline(xintercept = 0, linewidth = 0.25, colour = "grey80") +
  geom_abline(slope = 1, intercept = 0, linetype = "22", linewidth = 0.3, colour = "grey55") +
  annotate("text", x = -0.36, y = -0.36, label = "y = x", angle = 45, size = pt2mm(5.5), colour = "grey45", hjust = 1, vjust = 1.3) +   # below the line, empty corner
  geom_point(size = 1.35, shape = 21, fill = COL$blue, colour = "white", stroke = 0.2, alpha = 0.92) +
  ggtext::geom_richtext(data = data.frame(x = -Inf, y = Inf, label = sprintf("Pearson r = %.2f<br>%s; %d pairs", rdv$estimate,
                                                                               p_md(rdv$p.value), nrow(cs))),
                        aes(x, y, label = label), inherit.aes = FALSE, hjust = 0, vjust = 1, family = FONT, size = pt2mm(5.6),
                        colour = COL$ink, lineheight = 1.1, fill = NA, label.colour = NA, label.padding = unit(3, "pt")) +
  scale_x_continuous(breaks = c(-0.4, -0.2, 0, 0.2, 0.4)) + scale_y_continuous(breaks = c(-0.4, -0.2, 0, 0.2, 0.4)) +
  coord_equal(xlim = c(-0.6, 0.4), ylim = c(-0.6, 0.4), expand = FALSE) +
  labs(title = NULL, x = "Discovery partial ρ", y = "Validation partial ρ")
# --- S5c: all 14 metabolic programs (order and names as Fig. 3b) by cell type; horizontal colour bar top-left ---
ps <- rd("03_immunometabolism_patient_celltype_scores.csv")
mets <- c("Glycolysis","mTORC1_Signaling","Cholesterol_Homeostasis","Lysosomal_Lipid_LAM","Lipid_Efflux_PPAR",
          "Bile_Lipid_Metabolism","Peroxisome_Lipid","Glutathione_Redox","ROS_Antioxidant","Xenobiotic_Detox",
          "Heme_Iron_Metabolism","OXPHOS","Fatty_Acid_Metabolism","Purine_Adenosine_CD39")
met_lbl5 <- setNames(c("Glycolysis","mTORC1 signalling","Cholesterol homeostasis","Lysosomal lipid (LAM)","Lipid efflux (PPAR)",
                       "Bile acid metabolism","Peroxisome","Glutathione redox","ROS/antioxidant","Xenobiotic metabolism",
                       "Heme metabolism","OXPHOS","Fatty acid metabolism","Purine/adenosine (CD39)"), mets)
pz <- melt(ps[n_cells >= 10, c("patient", "ct", "cohort", mets), with = FALSE], id.vars = c("patient", "ct", "cohort"))
pz[, z := (value - mean(value)) / sd(value), by = .(variable, cohort)]
pzm <- pz[, .(z = mean(z), n = uniqueN(patient)), by = .(ct, variable)]
ctord <- pzm[variable == "Lysosomal_Lipid_LAM"][order(z)]$ct                       # rows ordered by the LAM score
pzm[, ct := factor(ct, levels = ctord)][, variable := factor(met_lbl5[as.character(variable)], levels = met_lbl5)]
s5c <- ggplot(pzm, aes(variable, ct, fill = z)) +
  geom_tile(colour = "white", linewidth = 0.3) +
  scale_fill_gradient2(low = DIVERGE["low"], mid = DIVERGE["mid"], high = DIVERGE["high"], limits = c(-1.5, 1.5), breaks = c(-1, 0, 1),
                       oob = squish, name = "Mean z") +
  scale_x_discrete(expand = c(0, 0)) + scale_y_discrete(expand = c(0, 0)) +
  labs(title = NULL, subtitle = NULL, x = NULL, y = NULL) +
  guides(fill = guide_colourbar(position = "inside", direction = "horizontal", title.position = "top", title.hjust = 0,
                                theme = theme(legend.key.width = unit(14, "mm"), legend.key.height = unit(1.8, "mm")))) +
  # colour bar in the empty lower-left corner, below the cell-type labels (user's hand edit 2026-12-23 14:02)
  theme(axis.text.x = element_text(angle = 45, hjust = 1), axis.line = element_blank(), axis.ticks = element_blank(),
        legend.position.inside = S5C_LEG, legend.justification.inside = c(0, 1), legend.margin = margin(0, 0, 0, 0),
        legend.background = element_blank())
save_fig(((s5a / s5b) + plot_layout(heights = c(1, 1.05)) | s5c) + plot_layout(widths = c(1, 1.02)) + plot_annotation(tag_levels = "a"),
         "FigS5_immunometabolism_robustness", 183, 135)
save_panels("FigS5", list(a = pn(s5a, S5A[1], S5A[2]), b = pn(s5b, S5B[1], S5B[2]), c = pn(s5c, S5C[1], S5C[2])))

# ---------------- S6 GSE232911 all axes ----------------
g9 <- rd("03_GSE232911_multi_axis_scores.csv")
axes <- c("LAM_Genetic_Axis","ECM_Proteolysis","Stromal_Integrity_Gen","Myeloid_Innate_Gen","Adaptive_GZMK_GZMA","IFN_CXCL9_10_STAT1","TLS_B_Axis")
axl <- setNames(c("LAM","ECM proteolysis","Stromal integrity","Myeloid innate","GZMK/GZMA","IFN","B cell / TLS"), axes)
g9[, cond := factor(fifelse(group == "Control", "Control", fifelse(thrombus == "Thrombus-covered", "AAA, thrombus", "AAA, no thrombus")),
                    levels = c("Control", "AAA, no thrombus", "AAA, thrombus"))]
g9[, tunica := factor(tunica, levels = c("Media", "Adventitia"))]
gl <- melt(g9[, c("sample", "patient", "cond", "tunica", axes), with = FALSE], id.vars = c("sample", "patient", "cond", "tunica"))
gl[, variable := factor(axl[as.character(variable)], levels = axl)]
COND <- c("Control" = "#BDBDBD", "AAA, no thrombus" = COL$amber, "AAA, thrombus" = COL$red)
s6a <- ggplot(gl, aes(tunica, value)) +
  geom_boxplot(aes(fill = cond), outlier.shape = NA, linewidth = 0.25, width = 0.7, position = position_dodge(0.8)) +
  facet_wrap(~ variable, nrow = 1, scales = "free_y") +
  scale_fill_manual(values = COND, name = NULL) +
  labs(title = "All seven axes by layer and thrombus coverage (GSE232911)", x = NULL, y = "Axis score (z)") +
  theme(legend.position = "bottom", strip.text = element_text(size = BASE - 0.5))
pr <- dcast(gl[cond != "Control"], patient + cond + variable ~ tunica, value.var = "value", fun.aggregate = mean)[!is.na(Media) & !is.na(Adventitia)]
prl <- melt(pr, measure.vars = c("Media", "Adventitia"), variable.name = "tunica")
prl[, tunica := factor(tunica, labels = c("Med", "Adv"))]
s6b <- ggplot(prl[variable %in% axl[c("LAM_Genetic_Axis", "TLS_B_Axis", "Adaptive_GZMK_GZMA", "IFN_CXCL9_10_STAT1")]], aes(tunica, value)) +
  geom_line(aes(group = interaction(patient, cond)), colour = "grey70", linewidth = 0.2, alpha = 0.7) +
  geom_point(aes(colour = cond), size = 0.6, stroke = 0) +
  stat_summary(aes(group = 1), fun = median, geom = "line", colour = COL$ink, linewidth = 0.7) +
  facet_wrap(~ variable, nrow = 1, scales = "free_y") +
  scale_colour_manual(values = COND, guide = "none") +
  labs(title = "Within-patient media vs adventitia (AAA)", subtitle = sprintf("Same patient and segment (%d pairs); black, median", nrow(pr) / length(axes)),
       x = NULL, y = "Axis score (z)") + theme(strip.text = element_text(size = BASE - 1), strip.clip = "off")
cm <- cor(g9[, ..axes], method = "spearman"); dimnames(cm) <- list(axl, axl)
cml <- as.data.table(as.table(cm))[, `:=`(V1 = factor(V1, levels = axl), V2 = factor(V2, levels = rev(axl)))]
s6c <- ggplot(cml, aes(V1, V2, fill = N)) +
  geom_tile(colour = "white", linewidth = 0.3) +
  geom_text(aes(label = sprintf("%.2f", N), colour = abs(N) > 0.6), size = pt2mm(5)) +
  scale_colour_manual(values = c(`TRUE` = "white", `FALSE` = COL$ink), guide = "none") +
  scale_fill_gradient2(low = DIVERGE["low"], mid = DIVERGE["mid"], high = DIVERGE["high"], limits = c(-1, 1), name = "Spearman ρ") +
  scale_x_discrete(expand = c(0, 0)) + scale_y_discrete(expand = c(0, 0)) +
  labs(title = "Correlation between axis scores", subtitle = sprintf("Sample level, n = %d (samples are not independent)", nrow(g9)), x = NULL, y = NULL) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1), axis.line = element_blank(), axis.ticks = element_blank(),
        legend.key.height = unit(4, "mm"), legend.key.width = unit(1.8, "mm"))
lmm <- rd("03_GSE232911_axis_LMM_results.csv")
S6D_TOP <- -20   # S6d colour bar: spacing (pt) that pulls the top legend down beside the column headers
# S6d: main-effect LMM heatmap (formerly Fig. 3c) (compact tiles; white text on dark tiles; horizontal colour bar) ---
ax_ord <- c("LAM_Genetic_Axis","ECM_Proteolysis","Stromal_Integrity_Gen","Myeloid_Innate_Gen","Adaptive_GZMK_GZMA","IFN_CXCL9_10_STAT1","TLS_B_Axis")
ax_lbl <- setNames(c("LAM","ECM proteolysis","Stromal integrity","Myeloid innate","GZMK/GZMA","IFN (CXCL9/10, STAT1)","B cell / TLS"), ax_ord)
s6lm <- rbind(lmm[, .(axis, ct = "AAA vs control", b = beta_AAA_vs_Ctrl, q = fdr_AAA)],
            lmm[, .(axis, ct = "Adventitia vs media", b = beta_Adv_vs_Med, q = fdr_Adv)],
            lmm[, .(axis, ct = "Thrombus vs free", b = beta_TH_vs_NTH, q = fdr_TH)])
s6lm[, axis := factor(ax_lbl[axis], levels = rev(ax_lbl))][, ct := factor(ct, levels = c("AAA vs control","Adventitia vs media","Thrombus vs free"),
                                    labels = c("AAA vs\ncontrol","Adventitia\nvs media","Thrombus\nvs free"))]
n_s <- nrow(g9); n_p <- uniqueN(g9$patient)
s6d <- ggplot(s6lm, aes(ct, axis, fill = b)) +
  geom_tile(colour = "white", linewidth = 0.5) +
  geom_text(aes(label = sub("-", "\u2212", sprintf("%+.2f%s", b, stars(q)), fixed = TRUE), colour = abs(b) > 0.85), size = pt2mm(6)) +
  scale_colour_manual(values = c(`TRUE` = "white", `FALSE` = COL$ink), guide = "none") +
  scale_fill_gradient2(low = DIVERGE["low"], mid = DIVERGE["mid"], high = DIVERGE["high"], midpoint = 0,
                       limits = c(-1.4, 1.4), breaks = c(-1, 0, 1), oob = squish, name = "β (LMM)") +
  scale_x_discrete(position = "top", expand = c(0, 0)) + scale_y_discrete(expand = c(0, 0)) +
  labs(title = NULL, subtitle = NULL, x = NULL, y = NULL) +   # sample numbers and star key are in the figure legend
  # colour bar in the empty top-left corner (user's mark): title above the bar, pulled down beside the column headers
  guides(fill = guide_colourbar(position = "top", direction = "horizontal", title.position = "top", title.hjust = 0,
                                theme = theme(legend.key.width = unit(14, "mm"), legend.key.height = unit(1.8, "mm")))) +
  theme(axis.line = element_blank(), axis.ticks = element_blank(), axis.text.x.top = element_text(lineheight = 0.95, margin = margin(b = 2)),
        legend.justification.top = "left", legend.location = "plot", legend.margin = margin(0, 0, 0, 2.5),   # 2.5 pt clear of the panel tag
        legend.box.spacing = unit(S6D_TOP, "pt"))
save_fig(s6a / (s6b | s6c) / ((s6d | plot_spacer()) + plot_layout(widths = c(0.36, 0.64))) + plot_layout(heights = c(0.8, 1, 0.62)) +
           plot_annotation(tag_levels = "a"), "FigS6_GSE232911_axes", 183, 206)
save_panels("FigS6", list(a = pn(s6a, 183, 68), b = pn(s6b, 90, 84), c = pn(s6c, 93, 84), d = pn(s6d, 66, 50)))

# ---------------- S7 deconvolution, all cell types ----------------
coh <- rd("04_deconv_per_cohort_AAA_vs_Ctrl.csv"); dc <- rd("04_bulk_deconvolution_5cohorts.csv")
cts <- unique(coh$celltype)
coh[, q := p.adjust(wilcox_p, "BH"), by = cohort]
# cell-state names as in Fig. 4, ordered by lineage (stromal, myeloid, T/NK, B) in all three panels
CT7 <- c(VSMC = "VSMC", Fibroblast = "Fibroblast", Endothelial = "Endothelial", Mac_C1Q_Res = "Mac C1Q+ resident",
         Mac_SPP1_LAM = "Mac SPP1+ LAM", Mono_Mac_IL1B = "Mono/Mac IL1B+", CD4_T_Memory = "CD4 memory T", CD8_GZMK = "CD8 GZMK+ T",
         Cytotoxic_CD8_NK = "Cytotoxic CD8/NK", Treg = "Treg", B_Plasma = "B/plasma")
stopifnot(setequal(cts, names(CT7)))
mns7 <- function(x) gsub("-", "\u2212", x, fixed = TRUE)
COH7 <- c("GSE232911", "GSE57691", "GSE47472", "GSE183464")           # largest to smallest
stopifnot(setequal(COH7, unique(coh$cohort)))
# --- S7a: per-cohort Hedges' g (no title; n under each cohort; horizontal colour bar in the lower-left corner) ---
S7A_LEG <- c(-0.31, 0.004)   # colour-bar anchor (top-left), panel npc
nlab <- unique(coh[, .(cohort, n_AAA, n_Ctrl)])[, lab := sprintf("%s\n%d vs %d", cohort, n_AAA, n_Ctrl)]
stopifnot(nrow(nlab) == 4)
coh[, x := factor(setNames(nlab$lab, nlab$cohort)[cohort], levels = setNames(nlab$lab, nlab$cohort)[COH7])]
coh[, y := factor(CT7[celltype], levels = rev(CT7))]
coh[, txt := paste0(mns7(sprintf("%+.1f", hedges_g)), stars(q))]
s7a <- ggplot(coh, aes(x, y, fill = hedges_g)) +
  geom_tile(colour = "white", linewidth = 0.3) +
  geom_text(aes(label = txt, colour = abs(hedges_g) > 1.6), size = pt2mm(BASE - 1)) +
  scale_colour_manual(values = c(`TRUE` = "white", `FALSE` = COL$ink), guide = "none") +
  scale_fill_gradient2(low = DIVERGE["low"], mid = DIVERGE["mid"], high = DIVERGE["high"], limits = c(-3, 3), breaks = c(-3, 0, 3),
                       labels = mns7, oob = squish, name = "Hedges' g") +
  scale_x_discrete(expand = c(0, 0)) + scale_y_discrete(expand = c(0, 0)) +
  guides(fill = guide_colourbar(direction = "horizontal", title.position = "top", title.hjust = 0,
                                theme = theme(legend.key.width = unit(14, "mm"), legend.key.height = unit(1.8, "mm")))) +
  labs(title = NULL, subtitle = NULL, x = NULL, y = NULL) +
  # colour bar in the empty lower-left corner, beside the cohort labels (user's arrow)
  theme(axis.text.x = element_text(size = BASE - 0.5, lineheight = 0.95), axis.line = element_blank(), axis.ticks = element_blank(),
        legend.position = "inside", legend.position.inside = S7A_LEG, legend.justification.inside = c(0, 1),
        legend.margin = margin(0, 0, 0, 0), legend.background = element_blank(),
        plot.margin = margin(3, 4, 9, 3))
# --- S7b: mean composition by lineage (no title; lineage key in two rows above the bars) ---
dk <- dc[cohort != "GSE98278" & (is.na(keep) | keep == TRUE)]
dk[, grp := fifelse(group == "Control", "Control", "AAA")]
grp6 <- c(VSMC = "VSMC", Fibroblast = "Fibroblast", Endothelial = "Endothelial", Mac_C1Q_Res = "Macrophage/monocyte",
          Mac_SPP1_LAM = "Macrophage/monocyte", Mono_Mac_IL1B = "Macrophage/monocyte", CD4_T_Memory = "T/NK",
          CD8_GZMK = "T/NK", Cytotoxic_CD8_NK = "T/NK", Treg = "T/NK", B_Plasma = "B/plasma")
cp <- melt(dk[, c("sample", "cohort", "grp", cts), with = FALSE], id.vars = c("sample", "cohort", "grp"))
cp[, variable := factor(grp6[as.character(variable)], levels = unique(grp6))]
cp <- cp[, .(f = sum(value)), by = .(sample, cohort, grp, variable)][, .(f = mean(f)), by = .(cohort, grp, variable)]
cp[, grp := factor(grp, levels = c("Control", "AAA"))][, cohort := factor(cohort, levels = COH7)]
pal11 <- setNames(c(COL$blue, "#7FA7C9", COL$lightgrey, COL$red, COL$teal, COL$purple), unique(grp6))
s7b <- ggplot(cp, aes(grp, f, fill = variable)) +
  geom_col(width = 0.75, colour = "white", linewidth = 0.15) +
  facet_wrap(~ cohort, nrow = 1) +
  scale_fill_manual(values = pal11, name = NULL) + scale_y_continuous(expand = c(0, 0), labels = percent) +
  guides(fill = guide_legend(nrow = 1)) +
  labs(title = NULL, subtitle = NULL, x = NULL, y = "Mean estimated fraction") +
  theme(legend.position = "top", legend.justification.top = "left", legend.location = "plot",
        legend.box.spacing = unit(2, "pt"), legend.margin = margin(0, 0, 0, 0), legend.key.size = unit(2.4, "mm"),
        legend.key.spacing.x = unit(1.8, "mm"), legend.text = element_text(size = BASE - 0.5),
        strip.text = element_text(size = BASE - 0.5), panel.spacing.x = unit(2.5, "mm"), plot.margin = margin(3, 4, 3, 3))
# --- S7c: GSE57691 strata, the 8 cell states not shown in Fig. 4c (P and FDR in markdown strips; tinted points as in Fig. 4c) ---
# Kruskal-Wallis and BH still run over all 11 cell states, so FDR values match Fig. 4c
IN4C <- c("CD8_GZMK", "B_Plasma", "VSMC")                 # = sel in script 17 (Fig. 4c)
stopifnot(IN4C %in% names(CT7))
CT7C <- CT7[setdiff(names(CT7), IN4C)]
d57 <- dc[cohort == "GSE57691" & keep == TRUE][, stage := factor(sub, levels = c("control", "small AAA", "large AAA"))]
kw <- rbindlist(lapply(cts, function(ct) data.table(celltype = ct, p = kruskal.test(d57[[ct]] ~ d57$stage)$p.value)))[, q := p.adjust(p, "BH")]
strip7 <- function(ct) sprintf("<b>%s</b><br>%s<br>%s", CT7[[ct]], p_md(kw[celltype == ct]$p), p_md(kw[celltype == ct]$q, "FDR"))
n57 <- d57[, .N, by = stage][order(stage)]
lv57 <- sprintf("%s\n(%d)", c("Ctrl", "Small", "Large"), n57$N)
m57 <- melt(d57[, c("stage", names(CT7C)), with = FALSE], id.vars = "stage", variable.name = "celltype", value.name = "f")
m57[, panel := factor(vapply(as.character(celltype), strip7, ""), levels = vapply(names(CT7C), strip7, ""))]
m57[, stage := factor(lv57[as.integer(stage)], levels = lv57)]
STG7 <- setNames(c("#BDBDBD", COL$amber, COL$red), lv57)
s7c <- ggplot(m57, aes(stage, f)) +
  geom_quasirandom(aes(colour = stage), size = 0.9, width = 0.2, alpha = 0.7, stroke = 0) +
  geom_boxplot(aes(fill = stage), width = 0.6, outlier.shape = NA, linewidth = 0.3, alpha = 0.55, colour = COL$ink) +
  facet_wrap(~ panel, nrow = 2, scales = "free_y") +
  scale_y_continuous(labels = function(b) mns7(format(b, trim = TRUE, drop0trailing = TRUE))) +
  scale_fill_manual(values = STG7, guide = "none") + scale_colour_manual(values = colorspace::darken(STG7, 0.25), guide = "none") +
  labs(title = NULL, subtitle = NULL, x = NULL, y = "Estimated fraction, GSE57691") +
  theme(strip.text = ggtext::element_markdown(size = BASE - 0.5, face = "plain", lineheight = 1.15, margin = margin(b = 2)),
        axis.text.x = element_text(size = BASE - 0.5, lineheight = 0.95), panel.spacing.x = unit(3, "mm"), panel.spacing.y = unit(3, "mm"),
        plot.margin = margin(3, 4, 3, 3))
S7A <- c(78, 61.5); S7B <- c(104, 80); S7C <- c(124, 98)   # panel sizes (mm)
save_fig(((s7a | s7b) + plot_layout(widths = c(0.78, 1.22))) / ((free(s7c) | plot_spacer()) + plot_layout(widths = c(S7C[1], 183 - S7C[1]))) + plot_layout(heights = c(0.82, 1)) + plot_annotation(tag_levels = "a"),
         "FigS7_deconvolution_all_celltypes", 183, 180)
save_panels("FigS7", list(a = pn(s7a, S7A[1], S7A[2]), b = pn(s7b, S7B[1], S7B[2]), c = pn(s7c, S7C[1], S7C[2])))

# ---------------- S8 classifier robustness ----------------
auc <- rd("04_ML_external_validation_AUC.csv"); en <- rd("04_ElasticNet_LinearSHAP_summary.csv"); xg <- rd("04_XGBoost_TreeSHAP_external_summary.csv")
auc[, split := factor(cohort, levels = c("CV5_GSE232911","Ext_GSE57691","Ext_GSE47472","Ext_GSE183464","Ext_Pooled_3Cohorts"),
                      labels = c("GSE232911\n5-fold CV","GSE57691","GSE47472","GSE183464","Pooled\nexternal"))]
MODN <- c(ElasticNet = "Elastic net", LASSO = "LASSO", RandomForest = "Random forest", XGBoost = "XGBoost")   # names as in Fig. 5a
auc[, model := factor(MODN[model], levels = rev(MODN))]                                                     # elastic net drawn on top
MOD <- setNames(c(COL$ink, COL$blue, COL$teal, COL$amber), MODN)
mns8 <- function(x) gsub("-", "\u2212", x, fixed = TRUE)
num8 <- function(b) mns8(format(b, trim = TRUE, drop0trailing = TRUE))
S8A <- c(64, 62); S8B <- c(58, 62); S8C <- c(60, 62)   # panel sizes (mm)
# --- S8a: AUC with 95% CI (no title; model key in the empty upper-left area) ---
s8a <- ggplot(auc, aes(auc, split, colour = model)) +
  geom_vline(xintercept = 0.5, linetype = "22", linewidth = 0.25, colour = "grey55") +
  geom_errorbar(aes(xmin = ci_lo, xmax = ci_hi), width = 0, linewidth = 0.35, orientation = "y", position = position_dodge(0.66)) +
  geom_point(size = 1.3, position = position_dodge(0.66)) +
  scale_colour_manual(values = MOD, breaks = unname(MODN), name = NULL) + scale_y_discrete(limits = rev) +
  guides(colour = guide_legend(nrow = 1)) +
  labs(title = NULL, x = "ROC AUC", y = NULL) +
  theme(axis.text.y = element_text(lineheight = 0.95),
        legend.position = "top", legend.justification.top = "left", legend.location = "plot",
        legend.box.spacing = unit(1, "pt"), legend.margin = margin(0, 0, 0, 0),
        legend.key.size = unit(2.4, "mm"), legend.key.spacing.x = unit(1.2, "mm"), legend.background = element_blank(),
        plot.margin = margin(3, 4, 3, 3))
# --- S8b: elastic net vs XGBoost importance (no title; statistic and key in the empty upper-left corner) ---
sh <- merge(en[, .(gene, en = mean_abs_shap_ext, t1 = in_Tier1_causal)], xg[, .(gene, xg = mean_abs_shap_ext)], by = "gene", all = TRUE)
shb <- sh[!is.na(en) & !is.na(xg)][, t1 := factor(fifelse(t1, "Tier-1 GWAS gene", "Not GWAS-prioritized"), levels = c("Tier-1 GWAS gene", "Not GWAS-prioritized"))]
ct8 <- suppressWarnings(cor.test(shb$en, shb$xg, method = "spearman"))
s8b <- ggplot(shb, aes(en, xg)) +
  geom_point(aes(fill = t1), shape = 21, size = 1.8, colour = "white", stroke = 0.25) +
  scale_fill_manual(values = c("Tier-1 GWAS gene" = COL$blue, "Not GWAS-prioritized" = COL$red), name = NULL) +
  annotate(ggtext::GeomRichText, x = -Inf, y = Inf, hjust = 0, vjust = 1, label.colour = NA, fill = NA, label.padding = unit(c(2, 2, 2, 2), "pt"),
           label = sprintf("Spearman ρ = %.2f<br>%s; %d genes", ct8$estimate, p_md(ct8$p.value), nrow(shb)), size = pt2mm(BASE - 1), family = FONT, colour = COL$ink) +
  scale_y_continuous(expand = expansion(mult = c(0.12, 0.05))) +   # room under the zero row for labels
  labs(title = NULL, x = "Elastic net mean |SHAP|", y = "XGBoost mean |SHAP|") +
  theme(legend.position = "inside", legend.position.inside = c(0.02, 0.80), legend.justification.inside = c(0, 1),
        legend.key.size = unit(2.4, "mm"), legend.background = element_blank(), plot.margin = margin(3, 4, 3, 3))
s8b <- leader_labels(s8b, shb[, .(x = en, y = xg, label = gene)], S8B[1], S8B[2], size_pt = 5, fontface = "italic",
                     avoid = list(c(0, 0.6, 0.62, 1), c(0.245, 0.07, 0.305, 0.135)))   # 2nd box: keep text clear of the CDKN2B dot
# --- S8c: XGBoost training vs external importance (no title; horizontal colour bar in the empty upper-left corner) ---
xg[, gene := factor(gene, levels = xg[order(mean_abs_shap_ext)]$gene)]
s8c <- ggplot(xg, aes(mean_abs_shap_tr, mean_abs_shap_ext)) +
  geom_abline(slope = 1, intercept = 0, linetype = "22", linewidth = 0.25, colour = "grey50") +
  geom_point(aes(fill = direction_cor), shape = 21, size = 1.8, colour = "white", stroke = 0.25) +
  scale_fill_gradient2(low = DIVERGE["low"], mid = "#E6E6E6", high = DIVERGE["high"], limits = c(-1, 1), breaks = c(-1, 0, 1),
                       labels = num8, na.value = "grey60", name = "Direction agreement") +
  guides(fill = guide_colourbar(direction = "horizontal", title.position = "top", title.hjust = 0,
                                theme = theme(legend.key.width = unit(12, "mm"), legend.key.height = unit(1.8, "mm")))) +
  labs(title = NULL, x = "Mean |SHAP|, training", y = "Mean |SHAP|, external") +
  theme(legend.position = "inside", legend.position.inside = c(0.03, 0.98), legend.justification.inside = c(0, 1),
        legend.background = element_blank(), plot.margin = margin(3, 4, 3, 3))
s8c <- leader_labels(s8c, xg[mean_abs_shap_ext > 0.1, .(x = mean_abs_shap_tr, y = mean_abs_shap_ext, label = as.character(gene))], S8C[1], S8C[2],
                     size_pt = 5, fontface = "italic", avoid = list(c(0, 0.72, 0.5, 1)))
# FigS8 is now drawn and saved by scripts/32_cns_fig5_figS8_ml.R; the two save lines below are the previous version
# save_fig((s8a | s8b | s8c) + plot_layout(widths = c(1.1, 1, 1)) + plot_annotation(tag_levels = "a"), "FigS8_classifier_robustness", 183, 62)
# save_panels("FigS8", list(a = pn(s8a, S8A[1], S8A[2]), b = pn(s8b, S8B[1], S8B[2]), c = pn(s8c, S8C[1], S8C[2])))
