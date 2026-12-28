#!/usr/bin/env Rscript
# 36_figures_realigned47472.R — Fig. 4, Fig. 5, FigS7 and FigS8 panels for the re-aligned GSE47472 matrix (scripts 34, 35).
# Plot code is read from scripts 17, 19 and 32; panels get the suffix "_realigned47472". Panels that do not depend on GSE47472 are not redrawn.
P <- "__AAA_ROOT__/AAA_Q1_multiomics"; SUF <- "_realigned47472"
part <- commandArgs(TRUE)[1]
source(file.path(P, "scripts/15_cns_theme.R")); RES <- file.path(P, "results_realigned47472"); nice <- function(x) gsub("_", " ", x)
save_panels0 <- save_panels; save_fig <- function(...) invisible(NULL)
KEEP <- list(Fig4 = c(a = "a", b = "b", e = "S", g = "S_2"), FigS7 = c(a = "a", b = "b"))                 # script panel -> file name (Fig4S, Fig4S_2 as renamed by the user)
save_panels <- function(fig, L) { k <- intersect(names(L), names(KEEP[[fig]])); L <- L[k]; names(L) <- paste0(KEEP[[fig]][k], SUF); if (length(L)) save_panels0(fig, L) }
src <- function(f) readLines(file.path(P, "scripts", f), warn = FALSE)
if (part == "4") { s <- src("17_cns_fig3_fig4.R"); s <- s[grep("^# =+ FIGURE 4 =+", s):length(s)]; s <- s[!grepl("^fwrite\\(", s)]; eval(parse(text = s)) }
if (part == "7") { s <- src("19_cns_supplementary.R"); s <- s[grep("^# -+ S7 deconvolution", s):(grep("^# -+ S8 classifier", s) - 1)]; s <- s[!grepl("^fwrite\\(", s)]; eval(parse(text = s)) }
if (part == "5") { s <- src("32_cns_fig5_figS8_ml.R"); s <- s[!grepl("^source\\(|^make\\(|^unlink\\(", s)]; save_panels <- save_panels0; eval(parse(text = s))
  make(c("GSE57691", "GSE47472", "GSE183464"), "realigned47472", "Pooled_all3") }
