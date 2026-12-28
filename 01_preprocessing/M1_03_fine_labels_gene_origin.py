"""M1-03: fine labels; Q1 gene origin; Q2 GZMK+CD8 per patient; Q3 functional state (patient-level pseudobulk).
Statistical unit = patient (AAA n = 7). Cells only used to build patient-level summaries."""
import numpy as np, pandas as pd, scanpy as sc, scipy.sparse as sp, scipy.stats as ss
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
ROOT = "__AAA_ROOT__/reanalysis_GZMK"
OUT = f"{ROOT}/results/M1"
a = sc.read_h5ad(f"{ROOT}/data/processed/discovery_annot.h5ad")  # NOTE: intermediate, regenerate with M1_02 (deleted after M1_03 to save disk)
tn = sc.read_h5ad(f"{ROOT}/data/processed/discovery_TNK.h5ad")
my = sc.read_h5ad(f"{ROOT}/data/processed/discovery_myeloid.h5ad")

tmap = {'0': 'CD4 Treg (CD39+)', '9': 'CD4 TOX+ Tph-like', '3': 'CD4 naive/CM', '4': 'CD4 naive/CM', '7': 'CD4 naive/CM',
        '2': 'CD4 memory', '13': 'CD4 memory', '16': 'CD4 memory', '12': 'CD4 GZMK+ memory',
        '1': 'T activated (CD69/AP-1)', '14': 'T activated (CD69/AP-1)', '5': 'CD8 GZMK+', '6': 'CD8 GZMK+',
        '11': 'NK & CD8 GZMB+ TEMRA', '10': 'ILC', '17': 'T cycling/other', '8': 'T low-quality', '15': 'T low-quality', '18': 'T low-quality'}
mmap = {'0': 'Mac SPP1+ LAM', '13': 'Mac SPP1+ LAM', '5': 'Mac C1Q+ HLA-II+', '2': 'Mac CD163+ LYVE1+', '6': 'Mac proliferating',
        '7': 'Mono/Mac IL1B+ CXCL8+', '8': 'Mac IFN+', '9': 'Mono classical', '1': 'Mono classical', '11': 'Mono classical',
        '10': 'Mono non-classical', '3': 'cDC2', '12': 'Myeloid stress (HSP)', '4': 'Myeloid low-quality'}
a.obs['fine'] = a.obs['major'].astype(str)
a.obs.loc[tn.obs_names, 'fine'] = tn.obs['sub'].astype(str).map(tmap).values
a.obs.loc[my.obs_names, 'fine'] = my.obs['sub'].astype(str).map(mmap).values
assert a.obs.fine.notna().all()
a.obs[['patient', 'group', 'dataset', 'major', 'fine']].to_csv(f"{OUT}/M1_cell_annotation.csv")
a.write_h5ad(f"{ROOT}/data/processed/discovery_annot_fine.h5ad", compression='gzip')

EXCL = ['Low-quality', 'Epithelial/acinar', 'Erythroid', 'T low-quality', 'Myeloid low-quality']
aaa = a[(a.obs.group == 'AAA') & ~a.obs.fine.isin(EXCL)].copy()
pats = sorted(aaa.obs.patient.unique()); print('AAA patients', pats)

# ---------- composition table ----------
comp = pd.crosstab(aaa.obs.fine, aaa.obs.patient)
comp.to_csv(f"{OUT}/M1_cellcounts_fine_by_patient_AAA.csv")
ctrl = a[(a.obs.group == 'Control')]
pd.crosstab(ctrl.obs.fine, ctrl.obs.patient).to_csv(f"{OUT}/M1_cellcounts_fine_by_patient_CONTROL.csv")

# ---------- Q1: origin of the 8 genes ----------
G8 = ['GZMK', 'GZMA', 'CCL5', 'CCL4', 'TENT5C', 'CRYBG1', 'TXK', 'CEMIP2']
cp10k = aaa.layers['counts'].multiply(1 / aaa.layers['counts'].sum(1)).tocsr() * 1e4
gi = [aaa.var_names.get_loc(g) for g in G8]
E = pd.DataFrame(cp10k[:, gi].toarray(), columns=G8, index=aaa.obs_names)
L = pd.DataFrame(aaa[:, G8].X.toarray(), columns=G8, index=aaa.obs_names)
obs = aaa.obs[['patient', 'fine']]
rows = []
for p in pats:
    o = obs[obs.patient == p]
    tot = E.loc[o.index].sum()
    for ct, oo in o.groupby('fine', observed=True):
        n = len(oo)
        for g in G8:
            rows.append(dict(patient=p, celltype=ct, gene=g, n_cells=n,
                             share_of_transcripts=E.loc[oo.index, g].sum() / tot[g] if tot[g] > 0 else np.nan,
                             mean_log=L.loc[oo.index, g].mean(), pct_expr=(L.loc[oo.index, g] > 0).mean()))
origin = pd.DataFrame(rows)
origin.to_csv(f"{OUT}/M1_Q1_gene_origin_by_patient.csv", index=False)
MINC = 10
ok = origin[origin.n_cells >= MINC]
summ = ok.groupby(['gene', 'celltype']).agg(n_pat=('patient', 'nunique'), med_mean_log=('mean_log', 'median'),
                                            med_pct=('pct_expr', 'median')).reset_index()
share = origin.groupby(['gene', 'celltype']).share_of_transcripts.median().rename('med_share').reset_index()
summ = summ.merge(share, on=['gene', 'celltype'], how='left')
# for each patient: top cell type by mean expression (cell types with >=10 cells)
top = ok.loc[ok.groupby(['patient', 'gene']).mean_log.idxmax()][['patient', 'gene', 'celltype']]
topc = top.groupby(['gene', 'celltype']).size().rename('n_pat_top').reset_index()
summ = summ.merge(topc, on=['gene', 'celltype'], how='left').fillna({'n_pat_top': 0})
summ.sort_values(['gene', 'med_mean_log'], ascending=[True, False]).to_csv(f"{OUT}/M1_Q1_gene_origin_summary.csv", index=False)
print('\n=== Q1 top-3 cell types per gene (median across AAA patients, cell types with >=10 cells/patient)')
for g in G8:
    s = summ[summ.gene == g].sort_values('med_mean_log', ascending=False).head(4)
    print(g, ' | '.join(f"{r.celltype}: mean={r.med_mean_log:.2f}, pct={r.med_pct:.0%}, share={r.med_share:.0%}, top_in={int(r.n_pat_top)}/{len(pats)}" for r in s.itertuples()))
    s2 = summ[summ.gene == g].sort_values('med_share', ascending=False).head(3)
    print('   largest transcript share:', ' | '.join(f"{r.celltype}: {r.med_share:.0%}" for r in s2.itertuples()))

# heatmap: median mean_log across patients
H = summ.pivot(index='celltype', columns='gene', values='med_mean_log')[G8]
H = H.loc[H.max(1).sort_values(ascending=False).index]
fig, ax = plt.subplots(figsize=(6, 10)); im = ax.imshow(H.values, aspect='auto', cmap='magma_r')
ax.set_xticks(range(len(G8))); ax.set_xticklabels(G8, rotation=60, ha='right'); ax.set_yticks(range(len(H))); ax.set_yticklabels(H.index, fontsize=7)
plt.colorbar(im, label='median (across AAA patients) mean log-norm expr'); ax.set_title('Q1: cellular source of 8 genes (AAA, n=7)')
plt.tight_layout(); plt.savefig(f"{OUT}/M1_Q1_gene_origin_heatmap.pdf"); plt.close()

# ---------- Q2: GZMK+ CD8 per patient ----------
tnk_types = [t for t in comp.index if t.startswith(('CD4', 'CD8', 'T ', 'NK', 'ILC')) and 'low-quality' not in t]
cd8_types = [t for t in comp.index if t.startswith('CD8')]
imm = [t for t in comp.index if t not in ['Endothelial', 'Fibroblast', 'SMC']]
q2 = pd.DataFrame({'CD8_GZMK_cells': comp.loc['CD8 GZMK+'], 'TNK_cells': comp.loc[tnk_types].sum(),
                   'CD8_cells': comp.loc[cd8_types].sum(), 'immune_cells': comp.loc[imm].sum()})
q2['pct_of_TNK'] = q2.CD8_GZMK_cells / q2.TNK_cells * 100
q2['pct_of_CD8_clusters'] = q2.CD8_GZMK_cells / q2.CD8_cells * 100
q2['pct_of_immune'] = q2.CD8_GZMK_cells / q2.immune_cells * 100
# cluster-free definition: CD8A/CD8B+ & GZMK+ & CD4- among CD3+ cells
x = sc.get.obs_df(aaa, keys=['CD3D', 'CD3E', 'CD8A', 'CD8B', 'CD4', 'GZMK', 'GZMB', 'patient'])
t = x[(x.CD3D > 0) | (x.CD3E > 0)]
cd8 = t[((t.CD8A > 0) | (t.CD8B > 0)) & (t.CD4 == 0)]
q2['CD3+CD8+ cells (marker-based)'] = cd8.groupby('patient').size()
q2['pct_GZMK+_among_CD3+CD8+'] = cd8.groupby('patient').apply(lambda d: (d.GZMK > 0).mean() * 100)
q2['pct_GZMK+GZMB-_among_CD3+CD8+'] = cd8.groupby('patient').apply(lambda d: ((d.GZMK > 0) & (d.GZMB == 0)).mean() * 100)
# per-patient marker specificity: log2FC of GZMK in CD8 GZMK+ cluster vs other T/NK, and AUC
spec = []
for p in pats:
    s = aaa[(aaa.obs.patient == p) & aaa.obs.fine.isin(tnk_types)]
    lab = (s.obs.fine == 'CD8 GZMK+').values
    if lab.sum() < 5: spec.append((p, np.nan, np.nan)); continue
    v = s[:, 'GZMK'].X.toarray().ravel()
    auc = ss.mannwhitneyu(v[lab], v[~lab]).statistic / (lab.sum() * (~lab).sum())
    spec.append((p, v[lab].mean() - v[~lab].mean(), auc))
spec = pd.DataFrame(spec, columns=['patient', 'GZMK_diff_mean_log', 'GZMK_AUC']).set_index('patient')
q2 = q2.join(spec)
q2['dataset'] = ['GSE166676' if p.startswith('P166') else 'GSE237230' for p in q2.index]
q2.round(3).to_csv(f"{OUT}/M1_Q2_GZMK_CD8_per_patient.csv")
print('\n=== Q2 GZMK+ CD8 T cells per AAA patient'); print(q2.round(2).to_string())
# controls (descriptive only, n=2, contaminated with non-vascular epithelium)
cc = pd.crosstab(ctrl.obs.fine, ctrl.obs.patient)
print('controls CD8 GZMK+ cells:', cc.loc['CD8 GZMK+'].to_dict() if 'CD8 GZMK+' in cc.index else 0,
      '| T/NK cells:', cc.loc[[t for t in cc.index if t.startswith(('CD4', 'CD8', 'T ', 'NK', 'ILC')) and 'low-quality' not in t]].sum().to_dict())
