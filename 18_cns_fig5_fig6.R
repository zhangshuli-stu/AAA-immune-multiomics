#!/usr/bin/env Rscript
# 18_cns_fig5_fig6.R — CNS-style redraw of Fig. 5 (classifier) and Fig. 6 (druggability)
# Fig. 6d is rebuilt from result tables; the original hand-scored 0–3 matrix is not reused.
source("__AAA_ROOT__/AAA_Q1_multiomics/scripts/15_cns_theme.R")

# ============================== FIGURE 5 ======================================
mns <- function(x) gsub("-", "\u2212", x, fixed = TRUE)                       # true minus signs
num_lab <- function(b) mns(format(b, trim = TRUE, drop0trailing = TRUE))
auc <- rd("04_ML_external_validation_AUC.csv")
roc <- rd("04_ElasticNet_ROC_curves.csv")
ss  <- rd("04_ElasticNet_LinearSHAP_summary.csv")
sv  <- rd("04_ElasticNet_LinearSHAP_top20_values.csv")
n_ext <- sv[gene == sv$gene[1], .N, by = cohort]
nE <- setNames(n_ext$N, n_ext$cohort)
# two-line column heads (user's layout): cohort, then n in smaller grey
hd5 <- function(a, b) sprintf("%s<br><span style='font-size:5.2pt;color:#6E6E6E'>%s</span>", a, b)
split_lab <- c(CV5_GSE232911 = hd5("GSE232911", "5-fold CV, n = 89"),
               Ext_GSE57691 = hd5("GSE57691", sprintf("n = %d", nE["GSE57691"])),
               Ext_GSE47472 = hd5("GSE47472", sprintf("n = %d", nE["GSE47472"])),
               Ext_GSE183464 = hd5("GSE183464", sprintf("n = %d", nE["GSE183464"])),
               Ext_Pooled_3Cohorts = hd5("Pooled external", sprintf("n = %d", sum(nE))))
auc[, split := factor(split_lab[cohort], levels = split_lab)]
auc[, model := factor(model, levels = rev(c("ElasticNet", "LASSO", "RandomForest", "XGBoost")),
                      labels = rev(c("Elastic net", "LASSO", "Random forest", "XGBoost")))]
# --- 5a: AUC grid (no title; colour bar in the empty top-left corner; a gap separates CV from the external tests) ---
F5A_LEG <- c(-0.126, 1.175)   # colour-bar anchor (top-left), panel npc; bar + end labels must stay right of the page edge
auc[, block := factor(fifelse(cohort == "CV5_GSE232911", "cv", "ext"), levels = c("cv", "ext"))]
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

# --- 5b: external ROC (no title; model named in the key title) ---
roc_lab <- c(Ext_Pooled_95 = "Pooled", Ext_GSE57691 = "GSE57691", Ext_GSE47472 = "GSE47472", Ext_GSE183464 = "GSE183464")
ra <- unique(roc[, .(cohort, auc)])
lv <- sprintf("%s, AUC %.2f", roc_lab[ra$cohort], ra$auc); names(lv) <- ra$cohort
roc[, curve := factor(lv[cohort], levels = lv[names(roc_lab)])]
ROCC <- setNames(c(COL$ink, COL$blue, COL$teal, COL$amber), lv[names(roc_lab)])
p5b <- ggplot(roc[order(curve, fpr, tpr)], aes(fpr, tpr, colour = curve)) +
  geom_abline(slope = 1, intercept = 0, linetype = "22", linewidth = 0.25, colour = "grey60") +
  geom_path(linewidth = 0.55) +
  scale_colour_manual(values = ROCC, name = "Elastic net, external") +
  coord_equal() + scale_x_continuous(expand = c(0.01, 0.01)) + scale_y_continuous(expand = c(0.01, 0.01)) +
  labs(title = NULL, x = "1 \u2212 specificity", y = "Sensitivity") +
  theme(legend.position = "inside", legend.position.inside = c(0.98, 0.03), legend.justification.inside = c(1, 0),
        legend.key.width = unit(3, "mm"), legend.key.height = unit(2.4, "mm"), legend.background = element_blank(),
        legend.title = element_text(size = BASE - 0.5), plot.margin = margin(3, 5, 3, 3))

# --- 5c: linear SHAP beeswarm (no title; horizontal colour bar in the empty lower-left corner) ---
F5C_LEG <- c(0.015, 0.02)
g16 <- ss$gene[1:16]
# gene labels in markdown: Tier-1 GWAS genes in blue (same blue as the bars in 5d), others in ink
gl  <- setNames(sprintf("<span style='color:%s'><i>%s</i></span>", ifelse(ss$in_Tier1_causal[1:16], COL$blue, COL$ink), g16), g16)
s16 <- sv[gene %in% g16][, glab := factor(gl[gene], levels = rev(gl))]
p5c <- ggplot(s16, aes(shap, glab)) +
  geom_vline(xintercept = 0, linewidth = 0.25, colour = "grey55") +
  geom_quasirandom(aes(colour = pmax(pmin(expr_z, 2.5), -2.5)), size = 0.7, width = 0.34, stroke = 0, orientation = "y") +
  scale_colour_gradient2(low = DIVERGE["low"], mid = "#E6E6E6", high = DIVERGE["high"], midpoint = 0, limits = c(-2.5, 2.5),
                         breaks = c(-2, 0, 2), labels = num_lab, name = "Expression (z)") +
  scale_x_continuous(labels = num_lab) +
  guides(colour = guide_colourbar(direction = "horizontal", title.position = "top", title.hjust = 0,
                                  theme = theme(legend.key.width = unit(13, "mm"), legend.key.height = unit(1.8, "mm")))) +
  labs(title = NULL, subtitle = NULL, x = "SHAP value (log-odds of AAA)", y = NULL) +
  theme(axis.text.y = ggtext::element_markdown(),
        legend.position = "inside", legend.position.inside = F5C_LEG, legend.justification.inside = c(0, 0),
        legend.background = element_blank(), plot.margin = margin(3, 4, 3, 3))

# --- 5d: mean |SHAP| (no title; label = elastic-net coefficient, explained in the legend) ---
d16 <- copy(ss[1:16])[, glab := factor(gl[gene], levels = rev(gl))]
d16[, src := factor(fifelse(in_Tier1_causal, "Tier-1 GWAS gene", "Not GWAS-prioritized"), levels = c("Tier-1 GWAS gene", "Not GWAS-prioritized"))]
p5d <- ggplot(d16, aes(mean_abs_shap_ext, glab, fill = src)) +
  geom_col(width = 0.7) +
  geom_text(aes(label = mns(sprintf("%+.2f", coef))), hjust = -0.2, size = pt2mm(5.2)) +
  scale_fill_manual(values = c("Tier-1 GWAS gene" = COL$blue, "Not GWAS-prioritized" = COL$red), name = NULL) +
  scale_x_continuous(expand = expansion(mult = c(0, 0.18))) +
  labs(title = NULL, subtitle = NULL, x = "Mean |SHAP|, external samples", y = NULL) +
  theme(axis.text.y = ggtext::element_markdown(), legend.position = "inside", legend.position.inside = c(0.98, 0.02),
        legend.justification.inside = c(1, 0), legend.key.size = unit(2.4, "mm"), legend.background = element_blank(),
        plot.margin = margin(3, 4, 3, 3))

F5A <- c(112, 44); F5B <- c(54, 52); F5C <- c(78, 68); F5D <- c(74, 68)   # panel sizes (mm); composite keeps b at width 52 and the bottom row at height 82 (sizes before the panels were shrunk)
fig5 <- ((p5a | p5b) + plot_layout(widths = c(F5A[1] - 22, 52))) / ((p5c | p5d) + plot_layout(widths = c(1, 1))) +
  plot_layout(heights = c(50, 82)) + plot_annotation(tag_levels = "a")
# Fig. 5 is now drawn and saved by scripts/32_cns_fig5_figS8_ml.R; the two save lines below are the previous version (5d, mean |SHAP|)
# save_fig(fig5, "Fig5_classifier_SHAP", 183, 138)
# save_panels("Fig5", list(a = pn(p5a, F5A[1], F5A[2], nobox = 1), b = pn(p5b, F5B[1], F5B[2]), c = pn(p5c, F5C[1], F5C[2]), d = pn(p5d, F5D[1], F5D[2])))

# ============================== FIGURE 6 ======================================
tr  <- rd("06_OT_target_tractability.csv")
dr  <- rd("06_OT_target_known_drugs_dedup.csv")
pdb <- rd("06_structural_drug_target_complexes.csv")
gen <- rd("02_AAA_genetic_causal_genes_summary.csv")
sp  <- rd("02_causal_genes_celltype_specificity.csv")
STAGE <- c("II", "III", "Approved")
drug_nm <- function(x) fifelse(grepl("[0-9]", x), toupper(x), tolower(x))   # INN in lower case; code names kept upper case

# --- 6a: Tier-1 genes with clinical-stage drugs, grouped by stage (no title; both keys inside the Phase III block) ---
# pathway classes are a manual annotation of gene function (stated in legend)
CLS <- c("Cytokine/myeloid" = COL$red, "Lipid" = COL$amber, "ECM proteolysis" = COL$purple, "Other vascular" = COL$blue)
t6 <- tr[is_tier1_causal == TRUE & max_stage_num >= 2]
t6[, cls := fifelse(gene_symbol %in% c("IL6R","IL6","NFKB1","PLA2G7"), "Cytokine/myeloid",
            fifelse(gene_symbol %in% c("HMGCR","PCSK9","CETP","LPA","LRP1"), "Lipid",
            fifelse(gene_symbol %in% c("MMP12","MMP3","PLAU"), "ECM proteolysis", "Other vascular")))]
t6[, cls := factor(cls, levels = names(CLS))]
t6 <- t6[order(max_stage_num, n_clinical_candidates, -as.integer(cls), -rank(gene_symbol))]
F6A_GAP <- 0.7                                                                # extra space between stage groups (in rows)
t6[, y := seq_len(.N) + F6A_GAP * (max_stage_num - min(max_stage_num))]
bands <- t6[, .(ymin = min(y) - 0.5 - F6A_GAP / 2, ymax = max(y) + 0.5 + F6A_GAP / 2), by = max_stage_num]
F6A_YL  <- range(bands$ymin, bands$ymax)
F6A_LEG <- c(0.645, (bands[max_stage_num == 3, (ymin + ymax) / 2] - F6A_YL[1]) / diff(F6A_YL))   # keys centred in the Phase III block
tint <- function(col, a) { m <- col2rgb(col) * a + 255 * (1 - a); setNames(rgb(m[1, ], m[2, ], m[3, ], maxColorValue = 255), names(col)) }  # opaque tint (no alpha in the PDF)
p6a <- ggplot(t6, aes(max_stage_num, y)) +
  geom_rect(data = bands[max_stage_num != 3], aes(xmin = -Inf, xmax = Inf, ymin = ymin, ymax = ymax), inherit.aes = FALSE, fill = "#F5F6F8") +
  geom_segment(aes(x = 1.6, xend = max_stage_num, yend = y, colour = cls), linewidth = 0.65) +
  geom_point(aes(fill = cls, size = n_clinical_candidates), shape = 21, colour = "white", stroke = 0.3) +
  geom_text(aes(x = max_stage_num + 0.245, label = n_clinical_candidates), hjust = 1, size = pt2mm(5.2)) +
  scale_x_continuous(breaks = 2:4, labels = STAGE, limits = c(1.6, 4.42), expand = c(0, 0)) +
  scale_y_continuous(breaks = t6$y, labels = t6$gene_symbol, limits = F6A_YL, expand = c(0, 0)) +
  scale_fill_manual(values = CLS, name = "Pathway") +
  scale_colour_manual(values = tint(CLS, 0.32), guide = "none") +
  scale_size(range = c(1.35, 3.8), breaks = c(1, 10, 30), name = "Clinical candidates") +
  labs(title = NULL, subtitle = NULL, x = "Maximum clinical stage", y = NULL) +
  guides(fill = guide_legend(override.aes = list(size = 2.1), order = 1),
         size = guide_legend(order = 2, nrow = 1, override.aes = list(fill = "grey55"),
                             theme = theme(legend.text.position = "bottom", legend.text = element_text(margin = margin(t = 0.5)),
                                           legend.key.spacing.x = unit(1.8, "mm")))) +
  theme(axis.text.y = element_text(face = "italic", margin = margin(r = 2)), axis.ticks.y = element_blank(),
        legend.position = "inside", legend.position.inside = F6A_LEG, legend.justification.inside = c(0, 0.5),
        legend.box = "vertical", legend.box.just = "left", legend.spacing.y = unit(1.8, "mm"),
        legend.title = element_text(size = BASE - 0.8, margin = margin(b = 1.5)),
        legend.key = element_blank(), legend.key.size = unit(2.7, "mm"), legend.key.spacing.x = unit(1, "mm"),
        legend.background = element_blank(), plot.margin = margin(3, 4, 3, 3))

# --- 6b: representative drugs, grouped by stage like 6a (no title; one key in the Phase III block, one in the Phase II block) ---
TIER <- c("Tier-1 GWAS target" = COL$blue, "Not GWAS-prioritized" = COL$red)      # same colours as Fig. 5
prio <- c("IL6R","IL6","PLA2G7","MMP12","PLAU","HMGCR","PCSK9","CETP","CDK6","NOX4","CCR5","JAK2")
rp <- dr[gene_symbol %in% prio & stage_num >= 2][order(-stage_num, drug_name), head(.SD, 2), by = gene_symbol]
rp[, lab := sprintf("<i>%s</i> · %s", gene_symbol, drug_nm(drug_name))]
rp[, grp := factor(names(TIER)[fifelse(is_tier1_causal, 1L, 2L)], levels = names(TIER))]
rp[, mod := factor(drug_type, levels = c("Small molecule", "Antibody", "Enzyme"))]; stopifnot(!anyNA(rp$mod), rp$stage_num %in% 2:4)
rp <- rp[order(stage_num, -as.integer(grp), -as.integer(mod), -rank(gene_symbol), -rank(drug_name))]
rp[, y := seq_len(.N) + F6A_GAP * (stage_num - min(stage_num))]
bandb <- rp[, .(ymin = min(y) - 0.5 - F6A_GAP / 2, ymax = max(y) + 0.5 + F6A_GAP / 2), by = stage_num]
F6B_YL  <- range(bandb$ymin, bandb$ymax)
F6B_MID <- function(s) (bandb[stage_num == s, (ymin + ymax) / 2] - F6B_YL[1]) / diff(F6B_YL)
F6B_X <- 0.54    # left edge of both keys; leaves room for the full group name used in 6c-e
p6b <- ggplot(rp, aes(stage_num, y)) +
  geom_rect(data = bandb[stage_num != 3], aes(xmin = -Inf, xmax = Inf, ymin = ymin, ymax = ymax), inherit.aes = FALSE, fill = "#F5F6F8") +
  geom_segment(aes(x = 1.6, xend = stage_num, yend = y, colour = grp), linewidth = 0.65) +
  geom_point(aes(fill = grp, shape = mod), size = 2.1, colour = "white", stroke = 0.3) +
  scale_x_continuous(breaks = 2:4, labels = STAGE, limits = c(1.6, 4.42), expand = c(0, 0)) +
  scale_y_continuous(breaks = rp$y, labels = rp$lab, limits = F6B_YL, expand = c(0, 0)) +
  scale_colour_manual(values = tint(TIER, 0.32), guide = "none") +
  scale_fill_manual(values = TIER, labels = c("Tier-1 GWAS target", "Not GWAS-prioritized"), name = "Target") +
  scale_shape_manual(values = c("Small molecule" = 21, "Antibody" = 24, "Enzyme" = 22), name = "Modality") +
  guides(shape = guide_legend(order = 1, override.aes = list(fill = "grey45", size = 2.1),
                              theme = theme(legend.position.inside = c(F6B_X, F6B_MID(3)), legend.justification.inside = c(0, 0.5))),
         fill = guide_legend(order = 2, override.aes = list(shape = 21, size = 2.1),
                             theme = theme(legend.position.inside = c(F6B_X, F6B_MID(2)), legend.justification.inside = c(0, 0.5)))) +
  labs(title = NULL, subtitle = NULL, x = "Highest clinical stage", y = NULL) +
  theme(axis.text.y = ggtext::element_markdown(vjust = 0.5, margin = margin(t = 1.4, r = 2)), axis.ticks.y = element_blank(), legend.position = "inside",
        legend.title = element_text(size = BASE - 0.8, margin = margin(b = 1.5)),
        legend.key = element_blank(), legend.key.size = unit(2.7, "mm"), legend.key.spacing.x = unit(1, "mm"),
        legend.background = element_blank(), plot.margin = margin(3, 4, 3, 3))

# --- 6c: ligand contacts (no title; criteria in the strips; PDB entry in grey under each target); rows grouped and coloured as in 6b ---
lig <- c("5I9I" = "darapladib", "5D2B" = "RXP470 analogue", "5L2I" = "palbociclib", "5ZA9" = "BB2-50F (amiloride analogue)",
         "1HWK" = "atorvastatin", "4MBS" = "maraviroc", "9T1U" = "ruxolitinib", "8J6F" = "tocilizumab Fab")
pd <- pdb[!is.na(n_pocket_residues_4A)]
pd[, lab := sprintf("<i>%s</i> · %s<br><span style='font-size:5.2pt;color:#7A7A7A'>%s, %.2f Å</span>", gene_symbol, lig[pdb_id], pdb_id, resolution_A)]
pd[, grp := factor(names(TIER)[fifelse(tr$is_tier1_causal[match(gene_symbol, tr$gene_symbol)], 1L, 2L)], levels = names(TIER))]; stopifnot(!anyNA(pd$grp))
pd <- pd[order(-as.integer(grp), n_pocket_residues_4A, gene_symbol)]
F6C_GAP <- 0.3
pd[, y := seq_len(.N) + F6C_GAP * (grp == names(TIER)[1])]
F6C_YL <- c(0.5 - F6C_GAP / 2, max(pd$y) + 0.5 + F6C_GAP / 2)
bandc  <- pd[grp == names(TIER)[2], .(ymin = F6C_YL[1], ymax = max(y) + 0.5 + F6C_GAP / 2)]
hd6c <- function(a, b) sprintf("**%s**<br><span style='font-size:5.6pt;color:#6E6E6E'>%s</span>", a, b)
MET <- c(n_pocket_residues_4A = hd6c("Pocket residues", "≤ 4 Å"), n_polar_hbonds_3.5A = hd6c("Polar contacts", "≤ 3.5 Å"),
         n_hydrophobic_res_4A = hd6c("Hydrophobic", "C–C contact ≤ 4 Å"))
pm <- melt(pd[, c("y", "grp", names(MET)), with = FALSE], id.vars = c("y", "grp"))
pm[, variable := factor(MET[as.character(variable)], levels = MET)]
p6c <- ggplot(pm, aes(value, y)) +
  geom_rect(data = bandc, aes(xmin = -Inf, xmax = Inf, ymin = ymin, ymax = ymax), inherit.aes = FALSE, fill = "#F5F6F8") +
  geom_segment(aes(x = 0, xend = value, yend = y, colour = grp), linewidth = 0.65) +
  geom_point(aes(fill = grp), shape = 21, size = 2.3, colour = "white", stroke = 0.3) +
  geom_text(aes(label = value), nudge_x = 1.9, hjust = 0, size = pt2mm(5.2)) +
  facet_wrap(~ variable, nrow = 1) +
  scale_x_continuous(limits = c(0, 30), breaks = c(0, 10, 20), expand = c(0, 0)) +
  scale_y_continuous(breaks = pd$y, labels = pd$lab, limits = F6C_YL, expand = c(0, 0)) +
  scale_colour_manual(values = tint(TIER, 0.32), guide = "none") + scale_fill_manual(values = TIER, name = NULL) +
  labs(title = NULL, subtitle = NULL, x = "Count", y = NULL) +
  theme(axis.text.y = ggtext::element_markdown(lineheight = 1.15, margin = margin(r = 2)), axis.ticks.y = element_blank(),
        strip.text = ggtext::element_markdown(size = BASE - 0.3, face = "plain", lineheight = 1.15, margin = margin(b = 2.5, t = 1)),
        # key in the empty top-left corner, level with the two-line strip titles
        legend.position = "inside", legend.position.inside = c(-0.055, 1.0095), legend.justification.inside = c(1, 0), legend.direction = "vertical",
        legend.key = element_blank(), legend.key.size = unit(2.7, "mm"), legend.key.spacing.x = unit(1, "mm"),
        legend.background = element_blank(), panel.spacing.x = unit(2.5, "mm"), plot.margin = margin(3, 4, 3, 3))

# 6d — data-derived evidence table
tg <- c("IL6R","SPP1","LIPA","PLA2G7","MMP12","PLAU","HMGCR","CDK6","CCR5","JAK2","STAT1")
spm <- sp[gene_symbol %in% tg, .SD[which.max(specificity)], by = .(gene_symbol, cohort)][, .(spec = mean(specificity), ct = paste(unique(ct), collapse = "/")), by = gene_symbol]
ev <- data.table(gene_symbol = tg)
ev <- merge(ev, gen[, .(gene_symbol, max_l2g, max_h4)], all.x = TRUE)
ev <- merge(ev, spm, all.x = TRUE)
ad <- rd("37_candidate_gene_summary.csv")   # AAA-control difference after adjustment for cell composition (Fig. 5)
ev <- merge(ev, ad[, .(gene_symbol = gene, adj = b_adjusted, adj_fdr = fdr_adjusted)], all.x = TRUE)
ev <- merge(ev, tr[, .(gene_symbol, stage = max_stage_num)], all.x = TRUE)
ev <- merge(ev, pdb[, .(gene_symbol, res = resolution_A)], all.x = TRUE)
fwrite(ev, file.path(OUT, "Fig6d_evidence_values.csv"))
# --- 6d as an evidence table: a thin track with a dot at the value, the number beside it; colours as in 6b and 6c ---
d6 <- ev[match(tg, gene_symbol)]
d6[, grp := factor(names(TIER)[fifelse(tr$is_tier1_causal[match(gene_symbol, tr$gene_symbol)], 1L, 2L)], levels = names(TIER))]
stopifnot(!anyNA(d6$grp), !is.unsorted(as.integer(d6$grp)))
F6D_GAP <- 0.6
d6[, y := rev(seq_len(.N)) + F6D_GAP * (grp == names(TIER)[1])]
F6D_TOP <- max(d6$y) + 0.62
bandd <- d6[grp == names(TIER)[2], .(ymin = min(y) - 0.5 - F6D_GAP / 2, ymax = max(y) + 0.5 + F6D_GAP / 2)]
# group names run vertically beside the gene names, which carry a bar in the group colour (no legend)
GRP6 <- d6[, .(y0 = min(y) - 0.38, y1 = max(y) + 0.38, yt = (min(y) + max(y)) / 2), by = grp][, lab := c("Tier-1 GWAS targets", "Not GWAS-\nprioritized")]
# column geometry in mm across the table: x0/x1 track, xn right edge of the numbers; track runs from 0 to vmax
TRK <- data.table(vv = c("max_l2g", "max_h4", "spec", "adj"), x0 = c(1, 12.6, 24.9, 36.6), xn = c(11, 22.6, 34.6, 47.5), vmax = c(1, 1, 1, 1.5))
TRK[, x1 := x0 + 4.8]
HDR <- data.table(x = c(5.65, 17.25, 29.55, 42.2, 57.4, 68.3), lab = c("L2G", "PP.H4", "Specificity", "Adj. diff.", "Stage", "PDB (Å)"))
BLK <- data.table(x0 = c(0.4, 24.3, 50.4), x1 = c(22.7, 48.6, 72), lab = c("Genetics", "Expression", "Druggability"))
tv <- merge(melt(d6[, c("gene_symbol", "grp", "y", "adj_fdr", TRK$vv), with = FALSE], id.vars = c("gene_symbol", "grp", "y", "adj_fdr"), variable.name = "vv"), TRK, by = "vv")
tv[, txt := fifelse(vv == "adj", sub("-", "\u2212", sprintf("%+.2f", value), fixed = TRUE), sprintf("%.2f", value))]
tv[, xd := x0 + pmin(pmax(value, 0), vmax) / vmax * (x1 - x0)]
# stage: four steps (I, II, III, approved); I/II fills the first step and half-tones the second
st <- d6[, .(k = 1:4), by = .(gene_symbol, grp, y, stage)][, x := 50.9 + (k - 1) * 1.5]
st[, state := fifelse(k <= stage, "full", fifelse(k - 0.5 <= stage, "half", "empty"))]
st <- st[stage > 0]
STX <- c("1" = "I", "1.5" = "I/II", "2" = "II", "2.5" = "II/III", "3" = "III", "4" = "Approved")
FILL6 <- c(setNames(TIER, paste(names(TIER), "full")), setNames(tint(TIER, 0.45), paste(names(TIER), "half")), setNames(rep("#E3E6EA", 2), paste(names(TIER), "empty")))
none <- rbind(tv[is.na(value), .(x = (x0 + xn) / 2, y)], d6[stage == 0, .(x = 57.4, y)], d6[is.na(res), .(x = 68.3, y)])
ts <- pt2mm(5.3); W6 <- 72.4
p6d <- ggplot(d6, aes(y = y)) +
  geom_rect(data = bandd, aes(xmin = 0, xmax = W6, ymin = ymin, ymax = ymax), inherit.aes = FALSE, fill = "#F5F6F8") +
  geom_segment(data = tv[!is.na(value)], aes(x = x0, xend = x1, yend = y), colour = "#E3E6EA", linewidth = 0.45) +
  geom_segment(data = tv[!is.na(value) & value > 0], aes(x = x0, xend = xd, yend = y, colour = grp), linewidth = 0.65) +
  geom_point(data = tv[!is.na(value)], aes(x = xd, fill = paste(grp, "full")), shape = 21, size = 1.75, colour = "white", stroke = 0.25) +
  geom_text(data = tv[!is.na(value)], aes(x = xn, label = txt), hjust = 1, size = ts) +
  geom_text(data = tv[vv == "adj" & adj_fdr < 0.05], aes(x = xn + 0.15), label = "*", hjust = 0, size = ts) +
  geom_point(data = st, aes(x = x, fill = paste(grp, state)), shape = 21, size = 1.45, colour = "white", stroke = 0.15) +
  geom_text(data = d6[stage > 0], aes(x = 56.5, label = STX[as.character(stage)]), hjust = 0, size = ts) +
  geom_text(data = d6[!is.na(res)], aes(x = 70.4, label = sprintf("%.2f", res)), hjust = 1, size = ts) +
  geom_text(data = d6[gene_symbol == "IL6R"], aes(x = 70.55), label = "*", hjust = 0, size = ts) +
  geom_text(data = none, aes(x = x), label = "–", colour = "grey70", size = ts) +
  geom_segment(data = BLK, aes(x = x0, xend = x1), y = F6D_TOP + 1.15, yend = F6D_TOP + 1.15, inherit.aes = FALSE, linewidth = 0.25, colour = COL$ink) +
  geom_text(data = BLK, aes(x = (x0 + x1) / 2, label = lab), y = F6D_TOP + 1.75, inherit.aes = FALSE, fontface = "bold", size = pt2mm(BASE - 0.3)) +
  geom_text(data = HDR, aes(x = x, label = lab), y = F6D_TOP + 0.55, inherit.aes = FALSE, size = pt2mm(BASE - 0.7), colour = "grey30") +
  geom_segment(data = GRP6, aes(x = -0.55, xend = -0.55, y = y0, yend = y1, colour = paste(grp, "bar")), inherit.aes = FALSE, linewidth = 0.55) +
  geom_text(data = GRP6, aes(x = -13.1, y = yt, label = lab, colour = paste(grp, "bar")), inherit.aes = FALSE, angle = 90, hjust = 0.5, vjust = 0.5, lineheight = 0.95, fontface = "bold", size = pt2mm(5.5)) +
  scale_fill_manual(values = FILL6, guide = "none") + scale_colour_manual(values = c(tint(TIER, 0.32), setNames(TIER, paste(names(TIER), "bar"))), guide = "none") +
  scale_y_continuous(breaks = d6$y, labels = d6$gene_symbol, expand = c(0, 0)) + scale_x_continuous(expand = c(0, 0)) +
  coord_cartesian(xlim = c(0, W6), ylim = c(bandd$ymin, F6D_TOP + 2.3), clip = "off") +
  labs(title = NULL, subtitle = NULL, x = NULL, y = NULL) +
  theme(axis.text.y = element_text(face = "italic", margin = margin(r = 4.4)), axis.text.x = element_blank(), axis.line = element_blank(), axis.ticks = element_blank(),
        axis.ticks.length = unit(0, "mm"), legend.position = "none", plot.margin = margin(3, 3, 3, 16))

F6A <- c(70, 84); F6B <- c(84, 84); F6C <- c(96, 78); F6D <- c(84, 78)   # panel sizes (mm)
fig6 <- ((p6a | p6b) + plot_layout(widths = c(F6A[1] - 14, F6B[1] - 34))) / ((p6c | p6d) + plot_layout(widths = c(F6C[1] - 34, F6D[1] - 10))) +
  plot_layout(heights = c(F6A[2], F6C[2])) + plot_annotation(tag_levels = "a")
save_fig(fig6, "Fig6_druggability", 183, 165)
F6CD_H <- 56   # height of the single panels c and d; F6C/F6D still set the assembled figure
save_panels("Fig6", list(a = pn(p6a, F6A[1], F6A[2]), b = pn(p6b, F6B[1], F6B[2]), c = pn(p6c, F6C[1], F6CD_H), d = pn(p6d, F6D[1], F6CD_H, nobox = 1)))
