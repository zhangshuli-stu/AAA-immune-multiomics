"""Phase-2 shared helpers: load both single-cell cohorts (AAA aneurysm-wall cells only, raw counts + log-normalised),
and assign one harmonised 'ct' (cell type) label with explicit, transparent rules.

Harmonised types (rules, applied identically in both cohorts):
  CD8 GZMK+        : cluster label 'CD8 GZMK+'
  CD8 GZMB+        : cytotoxic cluster ('NK & CD8 GZMB+ TEMRA') AND CD3(D/E/G) UMI>0 AND CD8(A/B) UMI>0
  NK               : cytotoxic cluster or CD56bright-like NK cluster AND CD3 UMI==0
  Treg             : discovery 'CD4 Treg (CD39+)'; validation 'CD4 Treg/TIGIT+' AND FOXP3 UMI>0 (that cluster mixes Treg/Tph)
  CD4 Th1-like     : CD4 non-naive, non-Treg T cells (memory / activated / GZMK+ memory / Tph / IL7R+ memory / resting / stress)
                     with CD4 UMI>0, CD8A/B UMI==0 and TBX21 UMI>0   (TBX21 is part of the definition -> not interpretable as a result)
  CD8 other        : remaining T cells (non CD8 GZMK+/GZMB+) with CD8A/B UMI>0 and CD4 UMI==0
  CD4 other        : remaining CD4 T cells (naive/CM, memory without TBX21, Tph-like etc.)
  Mac SPP1+        : 'Mac SPP1+ LAM'
  Mac CD163+LYVE1+ : discovery 'Mac CD163+ LYVE1+'; validation 'Mac C1Q+ CD163+ LYVE1+'
  Mac other        : other macrophage states (C1Q+ HLA-II+, CCL3/4+, IFN+, proliferating, low-genes)
  Mono/Mac IL1B+   : 'Mono/Mac IL1B+ CXCL8+'
  Monocyte         : classical / non-classical / intermediate monocytes
  DC               : cDC1 / cDC2 / pDC
  Fibroblast, VSMC, Endothelial : discovery labels; validation 'Fibroblast/SMC' split per cell by marker score
                     (VSMC = MYH11+CNN1+DES+ACTA2 > DCN+LUM+PDGFRA+C7 on log-normalised means)
  B/Plasma, Mast, Neutrophil, Other T (cycling, ILC/MAIT, metallothionein, low-quality T)
"""
import numpy as np, pandas as pd, scanpy as sc, scipy.sparse as sp
ROOT = "__AAA_ROOT__/reanalysis_GZMK"
EXCL_DISC = ["Low-quality", "Epithelial/acinar", "T low-quality", "Myeloid low-quality", "Proliferating", "Myeloid stress (HSP)"]

def _umi(a, genes):
    g = [x for x in genes if x in a.var_names]
    m = a[:, g].layers["counts"]
    return np.asarray(m.sum(1)).ravel()

def _lnmean(a, genes):
    g = [x for x in genes if x in a.var_names]
    m = a[:, g].X
    return np.asarray(m.mean(1)).ravel()

def load(cohort, region_keep=("center", "aneurysm"), corrected=True):
    if cohort == "discovery":
        a = sc.read_h5ad(f"{ROOT}/data/processed/discovery_annot_fine.h5ad")
        a = a[(a.obs.group == "AAA") & ~a.obs.fine.isin(EXCL_DISC)].copy()
        if corrected:  # M9 library-forensics correction (duplicated/chimeric cells removed); default ON from M11 onward
            m = pd.read_csv(f"{ROOT}/data/processed/M9_discovery_correction_mask.csv.gz", index_col=0).iloc[:, 0]
            a = a[~a.obs_names.isin(m[m].index)].copy()
        a.obs["region"] = "aneurysm"
    else:
        a = sc.read_h5ad(f"{ROOT}/data/processed/validation_counts.h5ad")
        a.layers["counts"] = a.X.copy()
        if region_keep is not None:
            a = a[a.obs.region.isin(region_keep)].copy()
    a.X = a.layers["counts"].copy()
    sc.pp.normalize_total(a, target_sum=1e4); sc.pp.log1p(a)
    a.obs["cohort"] = cohort
    a.obs["patient"] = a.obs.patient.astype(str); a.obs["fine"] = a.obs.fine.astype(str)
    a.obs["ct"] = assign(a, cohort)
    return a

def assign(a, cohort):
    f = a.obs.fine.astype(str).values
    cd3 = _umi(a, ["CD3D", "CD3E", "CD3G"]) > 0; cd8 = _umi(a, ["CD8A", "CD8B"]) > 0; cd4 = _umi(a, ["CD4"]) > 0
    tbx = _umi(a, ["TBX21"]) > 0; foxp3 = _umi(a, ["FOXP3"]) > 0
    ct = np.array(["Other"] * len(f), dtype=object)
    cyto = f == "NK & CD8 GZMB+ TEMRA"; nkb = f == "NK XCL1+ (CD56bright-like)"
    ct[f == "CD8 GZMK+"] = "CD8 GZMK+"
    ct[cyto & cd3 & cd8] = "CD8 GZMB+"
    ct[(cyto | nkb) & ~cd3] = "NK"
    ct[(cyto | nkb) & cd3 & ~cd8] = "Other T/NK"
    if cohort == "discovery":
        treg = f == "CD4 Treg (CD39+)"
        cd4pool = np.isin(f, ["CD4 memory", "CD4 GZMK+ memory", "T activated (CD69/AP-1)", "CD4 TOX+ Tph-like", "CD4 naive/CM"])
        mem = np.isin(f, ["CD4 memory", "CD4 GZMK+ memory", "T activated (CD69/AP-1)", "CD4 TOX+ Tph-like"])
        otherT = np.isin(f, ["T cycling/other", "ILC"])
    else:
        treg = (f == "CD4 Treg/TIGIT+") & foxp3
        cd4pool = np.isin(f, ["CD4 naive/CM", "T stress (HSP)", "T resting/other", "CD4 Treg/TIGIT+", "T memory IL7R+"]) & ~treg
        mem = np.isin(f, ["T stress (HSP)", "T resting/other", "CD4 Treg/TIGIT+", "T memory IL7R+"]) & ~treg
        otherT = np.isin(f, ["T cycling", "ILC/MAIT KLRB1+", "T metallothionein"])
    ct[treg] = "Treg"
    ct[cd4pool & cd8 & ~cd4] = "CD8 other"
    ct[cd4pool & ~(cd8 & ~cd4)] = "CD4 other"
    ct[mem & cd4 & ~cd8 & tbx] = "CD4 Th1-like"
    ct[otherT] = "Other T/NK"
    ct[f == "Mac SPP1+ LAM"] = "Mac SPP1+"
    ct[np.isin(f, ["Mac CD163+ LYVE1+", "Mac C1Q+ CD163+ LYVE1+"])] = "Mac CD163+LYVE1+"
    ct[np.isin(f, ["Mac C1Q+ HLA-II+", "Mac IFN+", "Mac proliferating", "Mac C1Q+ CCL3/4+", "Mac C1Q+ low-genes"])] = "Mac other"
    ct[f == "Mono/Mac IL1B+ CXCL8+"] = "Mono/Mac IL1B+"
    ct[np.isin(f, ["Mono classical", "Mono non-classical", "Mono intermediate C5AR1+"])] = "Monocyte"
    ct[np.isin(f, ["cDC1", "cDC2", "pDC"])] = "DC"
    ct[np.isin(f, ["B cell", "Plasma cell"])] = "B/Plasma"
    ct[f == "Mast cell"] = "Mast"; ct[f == "Neutrophil"] = "Neutrophil"
    ct[f == "Endothelial"] = "Endothelial"
    if cohort == "discovery":
        ct[f == "Fibroblast"] = "Fibroblast"; ct[f == "SMC"] = "VSMC"
    else:
        st = f == "Fibroblast/SMC"
        smc = _lnmean(a, ["MYH11", "CNN1", "DES", "ACTA2"]); fib = _lnmean(a, ["DCN", "LUM", "PDGFRA", "C7"])
        ct[st & (smc > fib)] = "VSMC"; ct[st & ~(smc > fib)] = "Fibroblast"
    return ct

ORDER = ["CD8 GZMK+", "CD8 GZMB+", "CD8 other", "CD4 Th1-like", "CD4 other", "Treg", "NK", "Other T/NK",
         "Mac SPP1+", "Mac CD163+LYVE1+", "Mac other", "Mono/Mac IL1B+", "Monocyte", "DC", "B/Plasma", "Mast", "Neutrophil",
         "Fibroblast", "VSMC", "Endothelial", "Other"]

def savefig(fig, path_noext):
    fig.savefig(path_noext + ".pdf", bbox_inches="tight"); fig.savefig(path_noext + ".svg", bbox_inches="tight")
