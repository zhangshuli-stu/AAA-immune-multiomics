#!/usr/bin/env Rscript
# 49_cns_fig3gh.R — Fig. 3g/h in the shared CNS style (replaces the ReportLab version from P0_261226/scripts/09_panels.py)
# g: disease x layer interaction of the LAM and ECM-proteolysis scores under three models (layout as Fig. 3c / 4b)
# h: adventitia - media score, one value per donor (layout as Fig. 3e / 4c)
# Data: P0_261226/results (scripts 02_layers.R and 14_score_composition.R there). Optional argument: another output folder.
source("__AAA_ROOT__/AAA_Q1_multiomics/scripts/15_cns_theme.R")
a1 <- commandArgs(trailingOnly = TRUE); if (length(a1)) OUT <- a1[1]
P0  <- file.path(PROJ, "P0_261226", "results")
AX  <- c(LAM_Genetic_Axis = "LAM", ECM_Proteolysis = "ECM proteolysis")
mns <- function(x) gsub("-", "\u2212", x, fixed = TRUE)
sci_md <- function(x) vapply(x, function(v) {                        # same FDR format as Fig. 4a
  if (v >= 0.1) return(sprintf("%.2f", v)); if (v >= 1e-3) return(sprintf("%.3f", v))
  e <- floor(log10(v)); sprintf("%.1f × 10<sup>\u2212%d</sup>", v / 10^e, -e) }, "")

# --- 3g: interaction estimates; filled = FDR < 0.05 (BH over the seven scores), as in Fig. 3c ---
MOD <- c(Original = "Original score", Disjoint = "*SPP1*, *PLAU* removed",
         flexible = "*SPP1*, *PLAU* removed,<br>cell fractions adjusted")
MCOL <- setNames(c("#4A4A4A", COL$blue, COL$teal), names(MOD))
cl <- c("axis", "model", "beta", "lo", "hi", "q")
g <- rbind(fread(file.path(P0, "Fig3_models.csv"))[layer == "Interaction" & model %in% c("Original", "Disjoint"), ..cl],
           fread(file.path(P0, "Fig3_score_composition.csv"))[layer == "Interaction" & model == "flexible", ..cl])[axis %in% names(AX)]
stopifnot(nrow(g) == 6)
g[, `:=`(ax = factor(AX[axis], levels = AX), y = factor(MOD[model], levels = rev(MOD)),
         fillk = fifelse(q < 0.05, model, "ns"), lab = fifelse(q < 0.05, sprintf("<b>%s</b>", sci_md(q)), sci_md(q)))]
X_TXT <- 0.17
p3g <- ggplot(g, aes(beta, y)) +
  geom_vline(xintercept = 0, linewidth = 0.3, colour = "grey60") +
  geom_linerange(aes(xmin = lo, xmax = hi, colour = model), linewidth = 0.45) +
  geom_point(aes(colour = model, fill = fillk), shape = 21, size = 1.8, stroke = 0.5) +
  ggtext::geom_richtext(aes(X_TXT, y, label = lab), hjust = 0, size = pt2mm(5.8), family = FONT, colour = COL$ink,
                        fill = NA, label.colour = NA, label.padding = unit(0, "pt")) +
  ggtext::geom_richtext(data = data.frame(x = X_TXT, y = Inf, label = "FDR<sub>int</sub>"), aes(x, y, label = label),
                        inherit.aes = FALSE, hjust = 0, vjust = -0.02, size = pt2mm(5.8), family = FONT, colour = COL$ink,
                        fill = NA, label.colour = NA, label.padding = unit(0, "pt")) +
  facet_wrap(~ ax, nrow = 1) +
  scale_colour_manual(values = MCOL, guide = "none") + scale_fill_manual(values = c(MCOL, ns = "white"), guide = "none") +
  scale_x_continuous(limits = c(-2.15, 1.25), breaks = c(-2, -1, 0), labels = function(b) mns(format(b, trim = TRUE)), expand = c(0, 0)) +
  coord_cartesian(clip = "off") +
  labs(x = "Disease × layer interaction, β (95% CI)", y = NULL) +
  theme(axis.text.y = ggtext::element_markdown(hjust = 1, lineheight = 1.15),
        strip.text = element_text(hjust = 0, margin = margin(b = 2.5, t = 1.5)),        # left-aligned: clear of the FDR header
        panel.spacing.x = unit(3, "mm"))

# --- 3h: donor-level layer difference after removing SPP1 and PLAU; box = median/IQR, diamond = mean (Welch test compares means) ---
d <- fread(file.path(P0, "Fig3_paired_scores.csv"))[model == "Disjoint" & axis %in% names(AX)]
w <- fread(file.path(P0, "Fig3_equal_donor.csv"))[model == "Disjoint" & axis %in% names(AX)]
n <- d[axis == names(AX)[1], .N, by = group]
stopifnot(!anyDuplicated(d[, .(patient, axis)]), n[group == "Control"]$N == w$n_control[1], n[group == "AAA"]$N == w$n_aaa[1])
strip <- setNames(sprintf("<b>%s</b><br>%s", AX, p_md(w[match(names(AX), axis)]$q, "FDR")), names(AX))
lv <- sprintf("%s (%d)", c("Control", "AAA"), n[match(c("Control", "AAA"), group)]$N)
d[, `:=`(panel = factor(strip[axis], levels = strip), grp = factor(lv[match(group, c("Control", "AAA"))], levels = lv))]
GRP <- setNames(c("#BDBDBD", COL$red), lv)
p3h <- ggplot(d, aes(grp, delta)) +
  geom_hline(yintercept = 0, linewidth = 0.25, colour = "grey85") +
  geom_quasirandom(aes(colour = grp), size = 1.1, width = 0.24, alpha = 0.7, stroke = 0) +
  geom_boxplot(aes(fill = grp), width = 0.58, outlier.shape = NA, linewidth = 0.3, alpha = 0.55, colour = COL$ink) +
  stat_summary(fun = mean, geom = "point", shape = 23, size = 1.5, stroke = 0.3, fill = "white", colour = COL$ink) +
  facet_wrap(~ panel, nrow = 1) +
  scale_fill_manual(values = GRP, guide = "none") + scale_colour_manual(values = colorspace::darken(GRP, 0.25), guide = "none") +
  scale_y_continuous(labels = function(b) mns(format(b, trim = TRUE))) +
  labs(x = NULL, y = "Adventitia − media score (z)") +
  theme(strip.text = ggtext::element_markdown(size = BASE - 0.5, face = "plain", lineheight = 1.15, margin = margin(b = 2)),
        axis.text.x = element_text(lineheight = 0.95), panel.spacing.x = unit(3, "mm"))

F3GH <- c(95.25, 38)   # mm; same height for both, they sit side by side
save_panels("Fig3", list(g = pn(p3g, F3GH[1], F3GH[2]), h = pn(p3h, F3GH[1], F3GH[2])))
