"""M9-08: sensitivity analysis after library-forensics corrections (M9_04-07) of the discovery cohort.
Corrections (conservative exclusion, no re-clustering):
  P166_AAA_2: drop cells whose barcode also occurs in AAA20190617Tissue (= P166_AAA_3 cells, duplicated) and drop XIST+ cells (2nd, female donor)
  P166_AAA_3: drop chrY+ cells (RPS4Y1/DDX3Y/UTY/KDM5D/EIF1AY UMI>0; male-donor cells of the same pool)
  P237_AAA_2 / P237_AAA_3: drop cells whose barcode occurs in both technical libraries of that patient (summed in M1_01, but M9_07 shows
                           these are not resequencing of the same cell -> possibly chimeric)
Re-computes per-patient CD8 GZMK+ metrics and the per-patient pseudobulk logFC (CD8 GZMK+ vs other T/NK) and compares to original.
Run: ~/miniforge3/envs/aaa_sc/bin/python -I -W ignore scripts/M9_08_discovery_corrected_sensitivity.py"""
import sys, glob, numpy as np, pandas as pd, scipy.stats as ss
sys.path.insert(0, "__AAA_ROOT__/reanalysis_GZMK/scripts"); import p2_common as P
OUT = f"{P.ROOT}/results/M9"; RAW = f"{P.ROOT}/data/raw"
bc = lambda f: set(pd.read_csv(f, header=None)[0].values)
b0617 = bc(glob.glob(f"{RAW}/GSE166676/*AAA20190617Tissue.barcodes.tsv.gz")[0])
pairs = {"P237_AAA_2": ("MUC22896", "MUC22897"), "P237_AAA_3": ("MUC22898", "MUC22899")}
dup = {k: bc(glob.glob(f"{RAW}/GSE237230/*{v[0]}_barcodes.tsv.gz")[0]) & bc(glob.glob(f"{RAW}/GSE237230/*{v[1]}_barcodes.tsv.gz")[0]) for k, v in pairs.items()}
a = P.load("discovery")
o = a.obs; raw_bc = pd.Series(o.index.str.replace(r"^P\d+_AAA_\d_", "", regex=True), index=o.index)
xist = P._umi(a, ["XIST"]) > 0; y = P._umi(a, ["RPS4Y1", "DDX3Y", "UTY", "KDM5D", "EIF1AY"]) > 0
drop = np.zeros(a.n_obs, bool)
drop |= (o.patient == "P166_AAA_2").values & (raw_bc.isin(b0617).values | xist)
drop |= (o.patient == "P166_AAA_3").values & y
for k in dup: drop |= (o.patient == k).values & raw_bc.isin(dup[k]).values
summ = o.assign(dropped=drop).groupby("patient").dropped.agg(["size", "sum"]).rename(columns={"size": "n_cells_before", "sum": "n_dropped"})
print(summ)
TNK = ["CD8 GZMK+", "CD8 GZMB+", "CD8 other", "CD4 Th1-like", "CD4 other", "Treg", "NK", "Other T/NK"]
def metrics(b, label):
    rows = []; gz = np.asarray(b[:, "GZMK"].X.todense()).ravel()
    for pid in sorted(b.obs.patient.unique()):
        m = (b.obs.patient == pid).values; t = m & b.obs.ct.isin(TNK).values; k = t & (b.obs.ct == "CD8 GZMK+").values
        x, z = gz[k], gz[t & ~k]
        rows.append(dict(version=label, patient=pid, n_cells=int(m.sum()), n_CD8GZMK=int(k.sum()), pct_of_TNK=100 * k.sum() / t.sum(),
                         GZMK_AUC=ss.mannwhitneyu(x, z).statistic / (len(x) * len(z))))
    return pd.DataFrame(rows)
def lfc(b):
    C = b.layers["counts"]; D = {}
    for pid in b.obs.patient.unique():
        m = (b.obs.patient == pid).values; t = m & b.obs.ct.isin(TNK).values; k = t & (b.obs.ct == "CD8 GZMK+").values
        xa = np.asarray(C[k].sum(0)).ravel(); xb = np.asarray(C[t & ~k].sum(0)).ravel(); ca, cb = xa / xa.sum() * 1e6, xb / xb.sum() * 1e6
        keep = (ca > 10) | (cb > 10); D[pid] = pd.Series(np.log2(ca + 1) - np.log2(cb + 1), index=b.var_names)[keep]
    return pd.DataFrame(D).fillna(0)
M0 = metrics(a, "original"); M1 = metrics(a[~drop], "corrected")
M = pd.concat([M0, M1]); M.round(3).to_csv(f"{OUT}/M9_8_discovery_corrected_per_patient.csv", index=False)
print(M.pivot(index="patient", columns="version", values=["n_CD8GZMK", "pct_of_TNK", "GZMK_AUC"]).round(2).to_string())
L0, L1 = lfc(a), lfc(a[~drop]); common = L0.index.intersection(L1.index)
KEY = ["GZMK", "CRTAM", "IFNG", "TNF", "CXCR6", "CCR5", "CXCR3", "EOMES", "TBX21", "LAG3", "HLA-DRA", "CD74", "SELL", "CCR7", "TCF7", "GZMB", "PRF1"]
kt = pd.DataFrame({"orig_mean_lfc": L0.reindex(KEY).mean(1), "orig_n_pos": (L0.reindex(KEY) > 0).sum(1),
                   "corr_mean_lfc": L1.reindex(KEY).mean(1), "corr_n_pos": (L1.reindex(KEY) > 0).sum(1)})
print(kt.round(2).to_string())
r = ss.spearmanr(L0.loc[common].mean(1), L1.loc[common].mean(1)).statistic
pp = {p: ss.spearmanr(L0.loc[common, p], L1.loc[common, p]).statistic for p in ["P166_AAA_2", "P166_AAA_3", "P237_AAA_2", "P237_AAA_3"]}
print("whole-transcriptome mean logFC spearman original vs corrected:", round(r, 3), {k: round(v, 3) for k, v in pp.items()})
kt.round(3).to_csv(f"{OUT}/M9_8_discovery_corrected_keygenes.csv")
summ.to_csv(f"{OUT}/M9_8_discovery_cells_dropped.csv")
pd.Series(drop, index=a.obs_names, name="dropped_in_correction").to_csv(f"{P.ROOT}/data/processed/M9_discovery_correction_mask.csv.gz")
