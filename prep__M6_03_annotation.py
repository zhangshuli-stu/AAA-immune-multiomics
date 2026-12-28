"""Transfer validated cluster labels to the integrated cells."""
import numpy as np, pandas as pd, scanpy as sc, scipy.stats as ss, scipy.sparse as sp, os
ROOT = "__AAA_ROOT__/reanalysis_GZMK"; OUT = f"{ROOT}/results/M6"; os.makedirs(OUT, exist_ok=True)
tmap = {"0": "CD4 naive/CM", "1": "T stress (HSP)", "2": "T resting/other", "3": "CD4 Treg/TIGIT+", "4": "T metallothionein",
        "5": "T memory IL7R+", "6": "CD8 GZMK+", "7": "CD8 GZMK+", "8": "NK & CD8 GZMB+ TEMRA", "9": "NK XCL1+ (CD56bright-like)",
        "10": "T cycling", "11": "ILC/MAIT KLRB1+"}
mmap = {"0": "cDC2", "1": "Mac C1Q+ CD163+ LYVE1+", "2": "Mac C1Q+ CCL3/4+", "3": "Mac C1Q+ low-genes", "4": "Mac SPP1+ LAM",
        "5": "Myeloid low-quality (T doublet)", "6": "Mono classical", "7": "Mono/Mac IL1B+ CXCL8+", "8": "Mono intermediate C5AR1+",
        "9": "Mono non-classical", "10": "cDC1"}
a = sc.read_h5ad(f"{ROOT}/data/processed/validation_sc_integrated.h5ad")
maj = pd.read_csv(f"{ROOT}/data/processed/validation_major.csv", index_col=0)
a.obs["major"] = maj.major.reindex(a.obs_names).values
t = sc.read_h5ad(f"{ROOT}/data/processed/validation_TNK.h5ad", backed="r"); m = sc.read_h5ad(f"{ROOT}/data/processed/validation_myeloid.h5ad", backed="r")
a.obs["fine"] = a.obs["major"].astype(str)
a.obs.loc[t.obs_names, "fine"] = t.obs["sub"].astype(str).map(tmap).values
a.obs.loc[m.obs_names, "fine"] = m.obs["sub"].astype(str).map(mmap).values
a = a[~a.obs.fine.isin(["Doublet (B/T)", "Myeloid low-quality (T doublet)"])].copy()
a.obs[["sample", "patient", "region", "dataset", "major", "fine"]].to_csv(f"{OUT}/M6_validation_cell_annotation.csv")
