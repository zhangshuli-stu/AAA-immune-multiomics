#!/usr/bin/env Rscript
# 25_GSE232911_layer_interaction.R — layer-specific effects and interaction tests for the seven GSE232911 axis scores.
# Main-effect models (Fig. 3c) average over media and adventitia. Here:
#   M1 disease x layer   (246 samples): score ~ group * layer + (1 | patient)              AAA vs control within each layer
#   M2 thrombus x layer  (220 AAA)    : score ~ layer * thrombus + (1 | patient)           thrombus-covered vs -free within each layer
#   M3 condition x layer (246 samples): score ~ cond * layer + (1 | patient)               each AAA site vs control within each layer
# Layer-specific effects come from the nested parameterisation (score ~ layer + layer:x), which is the same model;
# 95% CI and P use Satterthwaite df (lmerTest). BH FDR across the seven axes within each family (contrast x layer, interaction).
# Sensitivity: (S1) add a site random intercept, (1 | patient) + (1 | patient:site), because media and adventitia come from
# the same piece of wall; (S2) M2 restricted to the 34 patients sampled at both sites.
source("__AAA_ROOT__/AAA_Q1_multiomics/scripts/15_plot_theme.R")
suppressMessages(library(lmerTest))

g9 <- rd("03_GSE232911_multi_axis_scores.csv")
g9[, layer := factor(tunica, levels = c("Media", "Adventitia"))]
g9[, group := factor(group, levels = c("Control", "AAA"))]
g9[, thr := factor(thrombus, levels = c("Thrombus-free", "Thrombus-covered"))]
g9[, cond := factor(fifelse(group == "Control", "Control", fifelse(thr == "Thrombus-covered", "AAA_TH", "AAA_NTH")),
                    levels = c("Control", "AAA_NTH", "AAA_TH"))]
g9[, site := interaction(patient, thr, drop = TRUE)]
axes <- c(LAM_Genetic_Axis = "LAM", ECM_Proteolysis = "ECM proteolysis", Stromal_Integrity_Gen = "Stromal integrity",
          Myeloid_Innate_Gen = "Myeloid innate", Adaptive_GZMK_GZMA = "GZMK/GZMA", IFN_CXCL9_10_STAT1 = "IFN (CXCL9/10, STAT1)",
          TLS_B_Axis = "B cell / TLS")
paired_pts <- g9[group == "AAA", uniqueN(thr), by = patient][V1 == 2, patient]

# one fit -> rows of (term, beta, lo, hi, p); `keep` = regex of coefficient names to report
coefs <- function(f, d, keep, type) {
  m  <- suppressMessages(lmer(f, data = d))
  cf <- summary(m)$coefficients
  cf <- cf[grepl(keep, rownames(cf)), , drop = FALSE]
  q  <- qt(0.975, cf[, "df"])
  data.table(term = rownames(cf), beta = cf[, "Estimate"], lo = cf[, "Estimate"] - q * cf[, "Std. Error"],
             hi = cf[, "Estimate"] + q * cf[, "Std. Error"], p = cf[, "Pr(>|t|)"], singular = isSingular(m), type = type)
}
re_main <- "(1 | patient)"; re_site <- "(1 | patient) + (1 | site)"

run <- function(y, re, d_aaa) {
  f <- function(rhs) as.formula(paste(y, "~", rhs, "+", re))
  rbind(
    cbind(model = "M1", coefs(f("layer + layer:group"), g9,     "AAA$", "simple")),             # AAA vs control in each layer
    cbind(model = "M1", coefs(f("group * layer"),       g9,     ":", "inter")),                # disease x layer interaction
    cbind(model = "M2", coefs(f("layer + layer:thr"),   d_aaa,  "covered$", "simple")),         # thrombus effect in each layer
    cbind(model = "M2", coefs(f("layer * thr"),         d_aaa,  ":", "inter")),                # thrombus x layer interaction
    cbind(model = "M3", coefs(f("layer + layer:cond"),  g9,     "cond", "simple")),             # each AAA site vs control in each layer
    cbind(model = "M3", coefs(f("cond * layer"),        g9,     ":", "inter")))
}
res <- rbindlist(lapply(names(axes), function(a) rbind(
  cbind(axis = a, analysis = "main",            run(a, re_main, g9[group == "AAA"])),
  cbind(axis = a, analysis = "site_RE",         run(a, re_site, g9[group == "AAA"])),
  cbind(axis = a, analysis = "paired_34",       run(a, re_main, g9[group == "AAA" & patient %in% paired_pts])[model == "M2"]))))

# readable labels
res[, layer := fifelse(type == "simple", sub("^layer(Media|Adventitia):.*$", "\\1", term), "Interaction")]
stopifnot(res[, all(layer %in% c("Media", "Adventitia", "Interaction"))])
res[, contrast := fcase(model == "M1" & layer != "Interaction", "AAA vs control",
                        model == "M1", "Disease x layer",
                        model == "M2" & layer != "Interaction", "Thrombus-covered vs thrombus-free",
                        model == "M2", "Thrombus x layer",
                        model == "M3" & grepl("AAA_TH", term) & layer != "Interaction", "AAA thrombus-covered vs control",
                        model == "M3" & grepl("AAA_NTH", term) & layer != "Interaction", "AAA thrombus-free vs control",
                        model == "M3" & grepl("AAA_TH", term), "Thrombus-covered site x layer",
                        model == "M3", "Thrombus-free site x layer")]
res[, axis_label := axes[axis]]
res[, fdr := p.adjust(p, "BH"), by = .(analysis, contrast, layer)]          # across the seven axes
setcolorder(res, c("analysis", "axis", "axis_label", "model", "contrast", "layer", "beta", "lo", "hi", "p", "fdr", "singular", "term"))
fwrite(res[, !c("term", "type")], file.path(RES, "03_GSE232911_layer_interaction_LMM.csv"))

show <- function(an, ctr) {
  w <- dcast(res[analysis == an & contrast %in% ctr],
             axis_label ~ contrast + layer, value.var = c("beta", "fdr"))
  print(w, digits = 2)
}
cat("\n=== main: layer-specific effects (beta) and BH FDR ===\n")
x <- res[analysis == "main" & model %in% c("M1", "M2")]
x[, txt := sprintf("%+.2f [%+.2f, %+.2f] %s", beta, lo, hi, formatC(fdr, format = "g", digits = 2))]
print(dcast(x, axis_label ~ contrast + layer, value.var = "txt"))
cat("\n=== M3: each AAA site vs control by layer ===\n")
x <- res[analysis == "main" & model == "M3"]
x[, txt := sprintf("%+.2f [%+.2f, %+.2f] %s", beta, lo, hi, formatC(fdr, format = "g", digits = 2))]
print(dcast(x, axis_label ~ contrast + layer, value.var = "txt"))
cat("\n=== sensitivity: interaction FDR / thrombus effects ===\n")
x <- res[model %in% c("M1", "M2") ]
x[, txt := sprintf("%+.2f %s", beta, formatC(fdr, format = "g", digits = 2))]
print(dcast(x[layer == "Interaction"], axis_label ~ analysis + contrast, value.var = "txt"))
print(dcast(x[contrast == "Thrombus-covered vs thrombus-free"], axis_label ~ analysis + layer, value.var = "txt"))
cat("singular fits:", res[singular == TRUE, uniqueN(paste(axis, analysis, model))], "\n")
