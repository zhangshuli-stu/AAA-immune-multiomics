# 00_sc_loader.R – Shared read-only single-cell & bulk loader in isolated scratch project
suppressPackageStartupMessages({
  library(hdf5r)
  library(Matrix)
  library(data.table)
})

PROJ <- "__AAA_ROOT__/AAA_Q1_multiomics"
PROC <- file.path(PROJ, "data/processed")
RES  <- file.path(PROJ, "results")
FIGS <- file.path(PROJ, "figures")

EXCL_DISC <- c("Low-quality", "Epithelial/acinar", "T low-quality", "Myeloid low-quality",
               "Proliferating", "Myeloid stress (HSP)")

rd_cat <- function(g) {
  z <- g
  if (inherits(z, "H5Group")) {
    cats <- z[["categories"]][]
    codes <- z[["codes"]][]
    out <- rep(NA_character_, length(codes))
    ok <- codes >= 0
    out[ok] <- cats[codes[ok] + 1L]
    out
  } else {
    z[]
  }
}

read_h5ad <- function(f, layer = NULL) {
  h <- H5File$new(f, "r")
  on.exit(h$close_all())
  X <- if (is.null(layer)) h[["X"]] else h[["layers"]][[layer]]
  shp <- h5attr(X, "shape")
  genes <- h[["var"]][["_index"]][]
  cells <- h[["obs"]][["_index"]][]
  m <- sparseMatrix(
    i = as.integer(X[["indices"]][]) + 1L,
    p = as.integer(X[["indptr"]][]),
    x = as.numeric(X[["data"]][]),
    dims = as.integer(c(shp[2], shp[1]))
  )
  dimnames(m) <- list(genes, cells)
  o <- h[["obs"]]
  obs <- data.table(cell = cells)
  for (k in setdiff(names(o), "_index")) obs[[k]] <- rd_cat(o[[k]])
  list(counts = m, obs = obs)
}

umi <- function(m, g) {
  g <- intersect(g, rownames(m))
  if (length(g) == 0L) return(rep(0, ncol(m)))
  colSums(m[g, , drop = FALSE])
}

lognorm1e4 <- function(m) {
  s <- colSums(m)
  s[s == 0] <- 1
  m2 <- m %*% Diagonal(x = 1e4 / s)
  m2@x <- log1p(m2@x)
  dimnames(m2) <- dimnames(m)
  m2
}

assign_ct <- function(m, obs, cohort, lognorm) {
  f <- obs$fine
  cd3 <- umi(m, c("CD3D", "CD3E", "CD3G")) > 0
  cd8 <- umi(m, c("CD8A", "CD8B")) > 0
  cd4 <- umi(m, "CD4") > 0
  tbx <- umi(m, "TBX21") > 0
  foxp3 <- umi(m, "FOXP3") > 0

  ct <- rep("Other", length(f))
  cyto <- f == "NK & CD8 GZMB+ TEMRA"
  nkb  <- f == "NK XCL1+ (CD56bright-like)"
  ct[f == "CD8 GZMK+"] <- "CD8 GZMK+"
  ct[cyto & cd3 & cd8] <- "CD8 GZMB+"
  ct[(cyto | nkb) & !cd3] <- "NK"
  ct[(cyto | nkb) & cd3 & !cd8] <- "Other T/NK"

  if (cohort == "discovery") {
    treg <- f == "CD4 Treg (CD39+)"
    cd4pool <- f %in% c("CD4 memory", "CD4 GZMK+ memory", "T activated (CD69/AP-1)",
                        "CD4 TOX+ Tph-like", "CD4 naive/CM")
    mem <- f %in% c("CD4 memory", "CD4 GZMK+ memory", "T activated (CD69/AP-1)",
                    "CD4 TOX+ Tph-like")
    otherT <- f %in% c("T cycling/other", "ILC")
  } else {
    treg <- (f == "CD4 Treg/TIGIT+") & foxp3
    cd4pool <- f %in% c("CD4 naive/CM", "T stress (HSP)", "T resting/other",
                        "CD4 Treg/TIGIT+", "T memory IL7R+") & !treg
    mem <- f %in% c("T stress (HSP)", "T resting/other",
                    "CD4 Treg/TIGIT+", "T memory IL7R+") & !treg
    otherT <- f %in% c("T cycling", "ILC/MAIT KLRB1+", "T metallothionein")
  }
  ct[treg] <- "Treg"
  ct[cd4pool & cd8 & !cd4] <- "CD8 other"
  ct[cd4pool & !(cd8 & !cd4)] <- "CD4 other"
  ct[mem & cd4 & !cd8 & tbx] <- "CD4 Th1-like"
  ct[otherT] <- "Other T/NK"

  ct[f == "Mac SPP1+ LAM"] <- "Mac SPP1+ LAM"
  ct[f %in% c("Mac CD163+ LYVE1+", "Mac C1Q+ CD163+ LYVE1+")] <- "Mac CD163+ LYVE1+"
  ct[f %in% c("Mac C1Q+ HLA-II+", "Mac IFN+", "Mac proliferating",
              "Mac C1Q+ CCL3/4+", "Mac C1Q+ low-genes")] <- "Mac C1Q+ other"
  ct[f == "Mono/Mac IL1B+ CXCL8+"] <- "Mono/Mac IL1B+"
  ct[f %in% c("Mono classical", "Mono non-classical", "Mono intermediate C5AR1+")] <- "Monocyte"
  ct[f %in% c("cDC1", "cDC2", "pDC")] <- "DC"
  ct[f %in% c("B cell", "Plasma cell")] <- "B/Plasma"
  ct[f == "Mast cell"] <- "Mast"
  ct[f == "Neutrophil"] <- "Neutrophil"
  ct[f == "Endothelial"] <- "Endothelial"
  if (cohort == "discovery") {
    ct[f == "Fibroblast"] <- "Fibroblast"
    ct[f == "SMC"] <- "VSMC"
  } else {
    st <- f == "Fibroblast/SMC"
    lm_ <- function(g) colMeans(lognorm[intersect(g, rownames(lognorm)), , drop = FALSE])
    smc <- lm_(c("MYH11", "CNN1", "DES", "ACTA2"))
    fib <- lm_(c("DCN", "LUM", "PDGFRA", "C7"))
    ct[st & (smc > fib)] <- "VSMC"
    ct[st & !(smc > fib)] <- "Fibroblast"
  }
  ct
}

load_sc <- function(cohort, include_ctrl = FALSE, region_keep = c("center", "aneurysm")) {
  if (cohort == "discovery") {
    r <- read_h5ad(file.path(PROC, "discovery_annot_fine.h5ad"), layer = "counts")
    k <- !(r$obs$fine %in% EXCL_DISC)
    if (!include_ctrl) k <- k & (r$obs$group == "AAA")
    mk <- fread(file.path(PROC, "M9_discovery_correction_mask.csv.gz"))
    drop <- mk[[1]][as.logical(mk[[2]])]
    k <- k & !(r$obs$cell %in% drop)
    r$obs$region <- "aneurysm"
  } else {
    r <- read_h5ad(file.path(PROC, "validation_counts.h5ad"))
    k <- if (is.null(region_keep)) rep(TRUE, nrow(r$obs)) else r$obs$region %in% region_keep
  }
  m <- r$counts[, k]
  obs <- r$obs[k]
  ln <- lognorm1e4(m)
  ctv <- assign_ct(m, obs, cohort, ln)
  set(obs, j = "ct", value = ctv)
  set(obs, j = "cohort", value = cohort)
  set(obs, j = "nCount", value = colSums(m))
  set(obs, j = "nFeature", value = colSums(m > 0))
  list(counts = m, lognorm = ln, obs = obs)
}
