# M3: independent bulk cohorts. Unit = patient sample. Uses GEO series-matrix (author-normalized) values.
suppressPackageStartupMessages({library(GEOquery); library(limma); library(data.table); library(lme4); library(lmerTest)})
options(timeout = 1200)
ROOT <- "__AAA_ROOT__/reanalysis_GZMK"; RAW <- file.path(ROOT, "data/raw/bulk")
OUT <- file.path(ROOT, "results/M3"); dir.create(OUT, showWarnings = FALSE)
gpl_dir <- file.path(RAW, "gpl_cache"); dir.create(gpl_dir, showWarnings = FALSE)

load_gse <- function(gse, file, rawfile = NULL) {
  es <- getGEO(filename = file.path(RAW, gse, file), GSEMatrix = TRUE, getGPL = TRUE, destdir = gpl_dir)
  ex <- exprs(es); fd <- fData(es); pd <- pData(es)
  symcol <- intersect(c("Symbol", "ILMN_Gene", "Gene Symbol", "GENE_SYMBOL", "gene_assignment"), colnames(fd))[1]
  sym_all <- setNames(trimws(sub(" ///.*", "", as.character(fd[[symcol]]))), fd$ID)
  det <- NULL
  if (!is.null(rawfile)) {
    # author-provided non-normalized Illumina signal: log2 + quantile normalisation (limma); detection = 1 - p (GenomeStudio)
    r <- fread(file.path(RAW, gse, rawfile)); ids <- r[[1]]
    sigc <- grep("^Sample [0-9]+$", names(r)); detc <- sigc + 1
    raw <- as.matrix(r[, ..sigc]); rownames(raw) <- ids; det <- as.matrix(r[, ..detc]); rownames(det) <- ids
    stopifnot(ncol(raw) == ncol(ex))
    lx <- normalizeBetweenArrays(log2(pmax(raw, 1)), method = "quantile")
    # verify sample order against GEO processed values (per-probe centred): column-wise correlation must be maximal on the diagonal
    common <- intersect(rownames(lx), rownames(ex)); common <- common[rowSums(is.na(ex[common, ])) == 0]
    a <- t(scale(t(lx[common, ]), scale = FALSE)); b <- t(scale(t(ex[common, ]), scale = FALSE))
    cm <- cor(a, b); diag_ok <- all(apply(cm, 1, which.max) == seq_len(ncol(cm)))
    cat(gse, ": raw->GEO sample-order check (diagonal max) =", diag_ok, "; median diag r =", round(median(diag(cm)), 3), "\n")
    stopifnot(diag_ok)
    colnames(lx) <- colnames(ex); ex <- lx; colnames(det) <- colnames(ex)
  }
  sym <- sym_all[rownames(ex)]
  ok <- !is.na(sym) & sym != "" & rowSums(is.na(ex)) == 0
  ex <- ex[ok, ]; sym <- sym[ok]
  if (max(ex, na.rm = TRUE) > 50) ex <- log2(pmax(ex, 1))
  mm <- rowMeans(ex); o <- order(sym, -mm); k <- o[!duplicated(sym[o])]
  E <- ex[k, ]; rownames(E) <- sym[k]
  if (!is.null(det)) { d <- det[rownames(ex)[k], ]; DET <<- c(DET, setNames(list(setNames(rowMeans(d > 0.95), sym[k])), gse)) }
  list(E = E, pd = pd)
}
DET <- list()
SETS <- list(GZMK = "GZMK", T_cells = c("CD3D", "CD3E", "CD2"), Macrophage = c("CD68", "CD163", "CD14", "MS4A6A", "C1QA"),
  B_cells = c("MS4A1", "CD79A", "BANK1"), Complement_C1q = c("C1QA", "C1QB", "C1QC"),
  Complement_classical_stromal = c("C1R", "C1S", "C2", "C4A", "C4B", "C3"), ECM_degradation = c("MMP9", "MMP12", "MMP14", "MMP1", "MMP3", "CTSK", "CTSS", "PLAU", "ADAMTS4"),
  MMP9_12 = c("MMP9", "MMP12"), IFNG_axis = c("IFNG", "CXCL9", "CXCL10", "CXCL11", "STAT1", "GBP1"), Mac_inflammatory = c("IL1B", "CXCL8", "PTGS2", "EREG", "NLRP3", "OSM"),
  SMC_contractile = c("MYH11", "CNN1", "ACTA2", "SMTN", "LMOD1"))
G8 <- c("GZMK", "GZMA", "CCL5", "CCL4", "TENT5C", "FAM46C", "CRYBG1", "AIM1", "TXK", "CEMIP2", "TMEM2")
score <- function(E) { Z <- t(scale(t(E))); sapply(SETS, function(g) { g <- intersect(g, rownames(E)); if (!length(g)) return(rep(NA, ncol(E))); colMeans(Z[g, , drop = FALSE]) }) }

cohorts <- list(
  GSE57691 = list(file = "GSE57691_series_matrix.txt.gz", raw = "GSE57691_non-normalized_data.txt.gz", grp = function(pd) { d <- pd$`disease state:ch1`; ifelse(grepl("control", d, TRUE), "Control", ifelse(grepl("AAA", d), "AAA", "AOD")) },
                  sub = function(pd) pd$`disease state:ch1`),
  GSE47472 = list(file = "GSE47472_series_matrix.txt.gz", raw = "GSE47472_Rawdata_GEO_AAA_Neck.txt.gz", grp = function(pd) ifelse(grepl("donor|control", pd$characteristics_ch1.1, TRUE) | grepl("donor|control", pd$characteristics_ch1, TRUE), "Control", "AAA"),
                  sub = function(pd) pd$characteristics_ch1.1),
  GSE98278 = list(file = "GSE98278_series_matrix.txt.gz", grp = function(pd) rep("AAA", nrow(pd)), sub = function(pd) paste(pd$characteristics_ch1.1, "|", pd$characteristics_ch1.2)),
  GSE205071 = list(file = "GSE205071_series_matrix.txt.gz", grp = function(pd) rep("AAA", nrow(pd)), sub = function(pd) apply(pd[, grep(":ch1$", colnames(pd))], 1, paste, collapse = " | "))
)
allres <- list(); clin <- list(); assoc <- list()
for (nm in names(cohorts)) {
  co <- cohorts[[nm]]; gse <- sub("_.*", "", nm); dir <- if (!is.null(co$dir)) co$dir else gse
  cat("\n#####", nm, "\n")
  x <- tryCatch(load_gse(dir, co$file, co$raw), error = function(e) { cat("ERROR", conditionMessage(e), "\n"); NULL }); if (is.null(x)) next
  pd <- x$pd; E <- x$E
  grp <- co$grp(pd); subg <- co$sub(pd)
  print(table(grp, subg))
  S <- score(E); D <- data.table(sample = colnames(E), group = grp, sub = subg, S)
  for (g in intersect(G8, rownames(E))) D[[g]] <- E[g, ]
  fwrite(D, file.path(OUT, sprintf("M3_%s_scores.csv", nm)))
  # AAA vs control
  if (length(unique(grp[grp %in% c("AAA", "Control")])) == 2) {
    k <- grp %in% c("AAA", "Control"); des <- model.matrix(~ factor(grp[k], levels = c("Control", "AAA")))
    fit <- eBayes(lmFit(E[, k], des)); tt <- topTable(fit, coef = 2, number = Inf)
    gs <- intersect(G8, rownames(tt))
    r <- data.table(cohort = nm, gene = gs, logFC = tt[gs, "logFC"], P = tt[gs, "P.Value"], FDR_genomewide = tt[gs, "adj.P.Val"],
                    n_AAA = sum(grp == "AAA"), n_ctrl = sum(grp == "Control"))
    # effect size (Hedges g) for GZMK
    r$hedges_g <- sapply(gs, function(g) { a <- E[g, grp == "AAA"]; b <- E[g, grp == "Control"]; sp <- sqrt(((length(a) - 1) * var(a) + (length(b) - 1) * var(b)) / (length(a) + length(b) - 2)); (mean(a) - mean(b)) / sp * (1 - 3 / (4 * (length(a) + length(b)) - 9)) })
    allres[[nm]] <- r; print(r, digits = 3)
  }
  # within-AAA association: GZMK vs outcomes, adjusted for T/Mac/B
  A <- D[group == "AAA"]
  if (nrow(A) >= 15 && "GZMK" %in% rownames(E)) {
    s_ <- function(v) as.numeric(scale(v))
    for (y in c("Complement_C1q", "Complement_classical_stromal", "ECM_degradation", "MMP9_12", "IFNG_axis", "Mac_inflammatory", "SMC_contractile")) {
      B <- copy(A); for (v in c(y, "GZMK", "T_cells", "Macrophage", "B_cells")) B[[v]] <- s_(B[[v]])
      if (nm == "GSE205071") { B[, pid := gsub(".*age: ([0-9]+).*diameter: ([0-9.]+).*", "\\1_\\2", sub)] }
      f0 <- as.formula(paste(y, "~ GZMK")); f1 <- as.formula(paste(y, "~ GZMK + T_cells + Macrophage + B_cells"))
      if (nm == "GSE205071") { f0 <- update(f0, ~ . + (1|pid)); f1 <- update(f1, ~ . + (1|pid)); c0 <- summary(lmer(f0, B))$coef["GZMK", c(1, 5)]; c1 <- summary(lmer(f1, B))$coef["GZMK", c(1, 5)] } else {
        c0 <- summary(lm(f0, B))$coef["GZMK", c(1, 4)]; c1 <- summary(lm(f1, B))$coef["GZMK", c(1, 4)] }
      assoc[[paste(nm, y)]] <- data.table(cohort = nm, n = nrow(B), outcome = y, beta_unadj = c0[1], p_unadj = c0[2], beta_adj = c1[1], p_adj = c1[2])
    }
  }
  clin[[nm]] <- D
}
R1 <- rbindlist(allres); fwrite(R1, file.path(OUT, "M3_AAA_vs_control_candidates.csv"))
R2 <- rbindlist(assoc); R2[, fdr_adj := p.adjust(p_adj, "BH"), by = cohort]; fwrite(R2, file.path(OUT, "M3_GZMK_associations.csv"))
cat("\n=== GZMK associations (standardized beta; adj = T+Mac+B)\n"); print(dcast(R2, outcome ~ cohort, value.var = "beta_adj"), digits = 2)
print(dcast(R2, outcome ~ cohort, value.var = "p_adj"), digits = 2)
for (g in names(DET)) cat(g, "detection rate (det>0.95) of candidate genes:", paste(names(DET[[g]][intersect(G8, names(DET[[g]]))]), round(DET[[g]][intersect(G8, names(DET[[g]]))], 2), collapse = "; "), "; CD3E", round(DET[[g]]["CD3E"], 2), "\n")
saveRDS(clin, file.path(ROOT, "data/processed/M3_bulk_scores.rds"))
