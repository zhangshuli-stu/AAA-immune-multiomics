"""M1-02: major annotation + T/NK and myeloid sub-clustering (Harmony on patient)."""
import numpy as np, pandas as pd, scanpy as sc, harmonypy, sys
ROOT = "__AAA_ROOT__/reanalysis_GZMK"
a = sc.read_h5ad(f"{ROOT}/data/processed/discovery_qc_integrated.h5ad")
major = {'0': 'T cell', '1': 'T cell', '2': 'T cell', '15': 'NK/cytotoxic', '3': 'B cell', '4': 'B cell',
         '7': 'Plasma cell', '17': 'pDC', '11': 'Mast cell', '8': 'Myeloid', '9': 'Myeloid', '14': 'Myeloid',
         '19': 'Neutrophil', '10': 'Endothelial', '12': 'SMC', '13': 'Fibroblast', '18': 'Fibroblast', '5': 'Proliferating',
         '6': 'Low-quality', '16': 'Epithelial/acinar', '20': 'Epithelial/acinar', '21': 'Epithelial/acinar'}
a.obs['major'] = a.obs.leiden.astype(str).map(major)
assert a.obs.major.notna().all()

def recluster(sub, res, nhvg=2000, npc=30, seed=0):
    sub = sub.copy()
    sub.X = sub.layers['counts'].copy()
    sc.pp.normalize_total(sub, target_sum=1e4); sc.pp.log1p(sub)
    sc.pp.highly_variable_genes(sub, n_top_genes=nhvg, batch_key='patient', flavor='seurat')
    hv = sub.var.highly_variable & ~sub.var_names.str.match(r'^(MT-|RP[SL]\d|HB[AB]|TR[AB]V|IG[HKL]V)')
    s2 = sub[:, hv].copy(); sc.pp.scale(s2, max_value=10); sc.tl.pca(s2, n_comps=npc, random_state=seed)
    ho = harmonypy.run_harmony(s2.obsm['X_pca'], sub.obs, ['patient'], max_iter_harmony=20, random_state=seed)
    Z = np.asarray(ho.Z_corr); Z = Z if Z.shape[0] == sub.n_obs else Z.T
    sub.obsm['X_harmony'] = Z
    sc.pp.neighbors(sub, use_rep='X_harmony', n_neighbors=15, transformer='sklearn')
    sc.tl.umap(sub, random_state=seed)
    sc.tl.leiden(sub, resolution=res, key_added='sub', flavor='igraph', n_iterations=2, random_state=seed)
    return sub

# ---- T / NK ----
tn = recluster(a[a.obs.major.isin(['T cell', 'NK/cytotoxic'])], res=0.8)
# ---- myeloid (exclude neutrophils, pDC, mast: separate lineages) ----
my = recluster(a[a.obs.major.isin(['Myeloid'])], res=0.6)
tn.write_h5ad(f"{ROOT}/data/processed/discovery_TNK.h5ad", compression='gzip')
my.write_h5ad(f"{ROOT}/data/processed/discovery_myeloid.h5ad", compression='gzip')
a.write_h5ad(f"{ROOT}/data/processed/discovery_annot.h5ad", compression='gzip')

pd.set_option('display.width', 300); pd.set_option('display.max_columns', 60)
for name, s, genes in [
    ('TNK', tn, ['CD3D', 'CD4', 'CD8A', 'CD8B', 'CCR7', 'SELL', 'TCF7', 'LEF1', 'IL7R', 'FOXP3', 'CTLA4', 'IL2RA', 'ENTPD1', 'TIGIT',
                 'GZMK', 'GZMA', 'CCL5', 'CCL4', 'GZMB', 'GZMH', 'PRF1', 'GNLY', 'NKG7', 'FGFBP2', 'CX3CR1', 'KLRB1', 'ZNF683', 'ITGAE',
                 'PDCD1', 'HAVCR2', 'LAG3', 'TOX', 'CXCR6', 'TRDC', 'TRGC1', 'NCAM1', 'FCGR3A', 'KLRF1', 'MKI67', 'HSPA1A', 'CRYBG1', 'TXK', 'CEMIP2', 'TENT5C']),
    ('MYE', my, ['CD14', 'FCGR3A', 'S100A8', 'VCAN', 'FCN1', 'LYZ', 'CD68', 'C1QA', 'C1QC', 'CD163', 'LYVE1', 'MRC1', 'FOLR2', 'SELENOP',
                 'APOE', 'TREM2', 'SPP1', 'GPNMB', 'CD9', 'FABP5', 'MMP9', 'MMP12', 'MMP14', 'IL1B', 'TNF', 'CXCL8', 'NFKBIA', 'CCL3', 'CCL4',
                 'CXCL9', 'CXCL10', 'ISG15', 'HLA-DRA', 'CD1C', 'FCER1A', 'CLEC10A', 'CLEC9A', 'LAMP3', 'C3', 'C5AR1', 'CCR1', 'CCR5', 'F2R', 'MKI67'])]:
    g = [x for x in genes if x in s.var_names]
    df = sc.get.obs_df(s, keys=g + ['sub'])
    m = df.groupby('sub', observed=True).mean().round(2)
    m['n'] = s.obs['sub'].value_counts().reindex(m.index)
    m['npat'] = s.obs.groupby('sub', observed=True)['patient'].nunique()
    m['ctrl'] = s.obs.groupby('sub', observed=True)['group'].apply(lambda x: (x == 'Control').mean()).round(2)
    print('=====', name); print(m.T.to_string())
    sc.tl.rank_genes_groups(s, 'sub', method='wilcoxon')
    r = pd.DataFrame(s.uns['rank_genes_groups']['names']).head(15)
    for c in r.columns: print(name, c, ' '.join(r[c]))
