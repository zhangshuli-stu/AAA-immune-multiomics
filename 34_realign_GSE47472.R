#!/usr/bin/env Rscript
# 34_realign_GSE47472.R — corrected GSE47472 for the comparison version ("_realigned47472").
# In GSE47472_Rawdata_GEO_AAA_Neck.txt.gz the signal rows do not follow the probe IDs of the file. Its eight controls (Samples 15-22) are
# the same arrays as eight GSE57691 donors, so every signal row can be assigned to its probe by the exact signal values of these donors.
# Output: results_realigned47472/P3_bulk_cohorts_realigned47472.rds (as P3_bulk_cohorts.rds; only GSE47472$E changes). No original file is changed.
suppressPackageStartupMessages({ library(data.table); library(limma) })
PROJ <- "__AAA_ROOT__"; RAW <- file.path(PROJ, "reanalysis_GZMK/data/raw/bulk")
OUTR <- file.path(PROJ, "AAA_Q1_multiomics/results_realigned47472"); dir.create(OUTR, showWarnings = FALSE)
rr <- function(g, f) { r <- fread(file.path(RAW, g, f)); s <- grep("^Sample [0-9]+$", names(r)); list(id = r[[1]], S = as.matrix(r[, ..s]), D = as.matrix(r[, .SD, .SDcols = s + 1])) }
a <- rr("GSE57691", "GSE57691_non-normalized_data.txt.gz"); b <- rr("GSE47472", "GSE47472_Rawdata_GEO_AAA_Neck.txt.gz")
stopifnot(!anyDuplicated(a$id), !anyDuplicated(b$id), setequal(a$id, b$id))
ci <- 15:22; cj <- c(59, 60, 62, 63, 64, 65, 67, 68)                              # shared donors: columns in GSE47472 / GSE57691
key <- function(X) apply(X, 1, function(v) paste(sprintf("%.1f", v), collapse = "_"))
ka <- key(a$S[, cj]); kb <- key(b$S[, ci])
cat("probes", length(ka), "; same set of keys:", setequal(ka, kb), "; repeated keys in 57691:", sum(duplicated(ka) | duplicated(ka, fromLast = TRUE)), "\n")
amb <- kb %in% ka[duplicated(ka)] | kb %in% kb[duplicated(kb)]
true_id <- a$id[match(kb, ka)]; cat("rows matched:", sum(!is.na(true_id)), "; ambiguous rows:", sum(amb), "; rows already at the right probe:", sum(true_id == b$id, na.rm = TRUE), "\n")
keep <- !amb & !is.na(true_id); S <- b$S[keep, ]; rownames(S) <- true_id[keep]; stopifnot(!anyDuplicated(rownames(S)))
# check with the 14 AAA arrays, which were not used for matching: signal against the detection value of the same probe
D <- b$D[match(rownames(S), b$id), ]
rho <- rbind(as_uploaded = sapply(1:22, function(j) cor(b$S[, j], b$D[, j], method = "spearman")), realigned = sapply(1:22, function(j) cor(S[, j], D[, j], method = "spearman")))
colnames(rho) <- c(sprintf("AAA%d", 1:14), sprintf("Ctrl%d", 1:8)); print(round(rho, 3))
cat("GSE57691 signal-detection rho (range):", round(range(sapply(1:ncol(a$S), function(j) cor(a$S[, j], a$D[, j], method = "spearman"))), 3), "\n")
saveRDS(list(S = S, D = D, amb_ids = setdiff(b$id, rownames(S)), rho = rho), file.path(OUTR, "GSE47472_realigned_signal.rds"))

# ---- corrected expression matrix: same steps as load_gse() in reanalysis_GZMK/scripts/M3_bulk_cohorts.R ----
bulk <- readRDS(file.path(PROJ, "reanalysis_GZMK/data/processed/P3_bulk_cohorts.rds"))
gpl <- list.files(file.path(RAW, "gpl_cache"), "^GPL10558", full.names = TRUE)[1]
x <- readLines(gpl, warn = FALSE); i0 <- grep("table_begin", x); i1 <- grep("table_end", x); if (!length(i0)) { i0 <- grep("^ID\t", x)[1] - 1; i1 <- length(x) + 1 }
fd <- fread(text = x[(i0 + 1):(i1 - 1)], sep = "\t", quote = "", fill = TRUE); sym_all <- setNames(trimws(sub(" ///.*", "", as.character(fd$Symbol))), fd$ID)
to_gene <- function(S) { ex <- normalizeBetweenArrays(log2(pmax(S, 1)), method = "quantile"); sym <- sym_all[rownames(ex)]; ok <- !is.na(sym) & sym != "" & rowSums(is.na(ex)) == 0; ex <- ex[ok, ]; sym <- sym[ok]
  mm <- rowMeans(ex); o <- order(sym, -mm); k <- o[!duplicated(sym[o])]; E <- ex[k, ]; rownames(E) <- sym[k]; E }
old <- bulk$GSE47472$E; S0 <- b$S; rownames(S0) <- b$id; E0 <- to_gene(S0); colnames(E0) <- colnames(old)
stopifnot(setequal(rownames(E0), rownames(old))); d0 <- max(abs(E0[rownames(old), ] - old)); cat("pipeline check, uploaded order: max |difference| from the published matrix =", d0, "\n"); stopifnot(d0 < 1e-8)
E1 <- to_gene(S); colnames(E1) <- colnames(old); stopifnot(setequal(rownames(E1), rownames(old))); E1 <- E1[rownames(old), ]
# checks against knowledge outside this series
r232 <- rowMeans(bulk$GSE232911$E); r183 <- rowMeans(bulk$GSE183464$E)
f <- function(E, r) { g <- intersect(rownames(E), names(r)); round(cor(rowMeans(E)[g], r[g], method = "spearman"), 3) }
cat("mean gene level vs GSE232911: uploaded", f(old, r232), " realigned", f(E1, r232), "; vs GSE183464: uploaded", f(old, r183), " realigned", f(E1, r183), "\n")
for (p in list(c("MYH11","CNN1"), c("C1QA","C1QB"), c("LUM","DCN"), c("CD3D","CD2"), c("RPS4Y1","EIF1AY"))) cat(paste(p, collapse = "-"), "rho: uploaded", round(cor(old[p[1], ], old[p[2], ], method = "spearman"), 2), " realigned", round(cor(E1[p[1], ], E1[p[2], ], method = "spearman"), 2), "\n")
print(round(rbind(uploaded = rowMeans(old[c("MYH11","ACTA2","MGP","COL1A2","LUM","GAPDH","ALB"), ]), realigned = rowMeans(E1[c("MYH11","ACTA2","MGP","COL1A2","LUM","GAPDH","ALB"), ])), 1))
bulk$GSE47472$E <- E1; bulk$GSE47472$platform <- "Illumina GPL10558 (raw, rows re-aligned to probes -> quantile-normalised log2)"
saveRDS(bulk, file.path(OUTR, "P3_bulk_cohorts_realigned47472.rds")); cat("saved\n")
