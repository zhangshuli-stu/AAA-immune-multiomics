# P3_00: phase-3 shared cache of all verified human AAA bulk transcriptomes (re-uses M3 loader / M2 metadata; no new normalisation).
# Output: data/processed/P3_bulk_cohorts.rds = list(cohort = list(E = log2 matrix (genes x samples), meta = data.table(sample, group, patient, ...)))
suppressPackageStartupMessages({library(data.table)})
ROOT <- "__AAA_ROOT__/reanalysis_GZMK"
# --- M3 loader (identical code, sourced up to the DET definition) ---
src <- readLines(file.path(ROOT, "scripts/M3_bulk_cohorts.R")); i2 <- grep("^DET <- list", src)
eval(parse(text = src[1:i2]))
clin <- readRDS(file.path(ROOT, "data/processed/M3_bulk_scores.rds"))
C <- list()
# GSE232911 (HTA2.0, SST-RMA; built in M2)
x <- readRDS(file.path(ROOT, "data/processed/GSE232911_gene_matrix.rds")); D <- fread(file.path(ROOT, "results/M2/M2_sample_scores.csv"))
stopifnot(all(D$gsm == colnames(x$E)))
C$GSE232911 <- list(E = x$E, meta = D[, .(sample = gsm, title, group, patient, tunica, thrombus)], platform = "Affymetrix HTA 2.0 (SST-RMA, author)")
# Illumina cohorts via M3 loader
co <- list(GSE57691 = c("GSE57691_series_matrix.txt.gz", "GSE57691_non-normalized_data.txt.gz"), GSE47472 = c("GSE47472_series_matrix.txt.gz", "GSE47472_Rawdata_GEO_AAA_Neck.txt.gz"),
           GSE98278 = c("GSE98278_series_matrix.txt.gz", NA), GSE205071 = c("GSE205071_series_matrix.txt.gz", NA))
for (nm in names(co)) {
  xx <- load_gse(nm, co[[nm]][1], if (is.na(co[[nm]][2])) NULL else co[[nm]][2])
  M <- copy(clin[[nm]]); stopifnot(all(M$sample == colnames(xx$E)))
  M[, patient := sample]
  if (nm == "GSE205071") M[, patient := gsub(".*age: ([0-9]+).*diameter: ([0-9.]+).*", "\\1_\\2", sub)]
  M <- M[, .(sample, group, sub, patient)]
  if (nm == "GSE57691") M <- M[, keep := group %in% c("AAA", "Control")]
  C[[nm]] <- list(E = xx$E, meta = M, platform = if (is.na(co[[nm]][2])) "Illumina GPL10558 (author-normalised series matrix, log2)" else "Illumina GPL10558 (raw -> quantile-normalised log2)")
}
# GSE183464 RNA-seq FPKM (UTF-16 per-sample files; same parsing as M3_03)
fs <- sort(list.files(file.path(ROOT, "data/raw/bulk/GSE183464"), "^GSM.*txt.gz$", full.names = TRUE))
L <- lapply(fs, function(f) { con <- gzfile(f, encoding = "UTF-16"); t <- fread(text = paste(readLines(con, warn = FALSE), collapse = "\n"), sep = "\t"); close(con)
  setnames(t, 1:2, c("gene", "v")); t[, .(v = sum(v)), by = gene] })
genes <- Reduce(intersect, lapply(L, `[[`, "gene"))
X <- sapply(L, function(t) t[match(genes, gene), v]); rownames(X) <- genes; colnames(X) <- sub(".*_(.*)\\.txt\\.gz", "\\1", basename(fs))
E <- log2(X + 1); E <- E[rowMeans(X > 0.5) >= 0.25, ]
C$GSE183464 <- list(E = E, meta = data.table(sample = colnames(E), group = ifelse(grepl("^AAA", colnames(E)), "AAA", "Control"), patient = colnames(E)),
                    platform = "RNA-seq FPKM log2(x+1); genes with FPKM>0.5 in >=25% samples")
for (nm in names(C)) { cat(nm, dim(C[[nm]]$E), "\n"); print(C[[nm]]$meta[, .N, by = group]) }
saveRDS(C, file.path(ROOT, "data/processed/P3_bulk_cohorts.rds"))
