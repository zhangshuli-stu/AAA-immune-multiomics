"""M3-03: GSE183464 (RNA-seq FPKM, 7 AAA vs 7 control; UTF-16 files). GZMK & IFN-γ axis; adds to meta-analysis."""
import glob, gzip, io, numpy as np, pandas as pd, scipy.stats as ss
ROOT="__AAA_ROOT__/reanalysis_GZMK"
fs=sorted(glob.glob(f"{ROOT}/data/raw/bulk/GSE183464/GSM*.txt.gz"))
cols={}
for f in fs:
    t=gzip.open(f).read().decode('utf-16')
    d=pd.read_csv(io.StringIO(t),sep='\t',index_col=0); d=d.groupby(level=0).sum()
    cols[f.split('_')[-1].replace('.txt.gz','')]=d.iloc[:,0]
X=pd.DataFrame(cols); L=np.log2(X+1)
grp=np.array(['AAA' if c.startswith('AAA') else 'Control' for c in L.columns])
genes=['GZMK','GZMA','CCL5','CCL4','TENT5C','CRYBG1','TXK','CEMIP2','CD3E','CD8A','IFNG','CXCL9','CXCL10','CD68','C1QA','C3','MMP9','MMP12']
rows=[]
for g in genes:
    if g not in L.index: continue
    a,b=L.loc[g,grp=='AAA'],L.loc[g,grp=='Control']
    na,nb=len(a),len(b); sp=np.sqrt(((na-1)*a.var()+(nb-1)*b.var())/(na+nb-2)); J=1-3/(4*(na+nb)-9); gg=(a.mean()-b.mean())/sp*J if sp>0 else np.nan
    rows.append(dict(gene=g,mean_AAA=a.mean(),mean_ctrl=b.mean(),log2FC=a.mean()-b.mean(),hedges_g=gg,v=(na+nb)/(na*nb)+gg**2/(2*(na+nb)),p_wilcox=ss.mannwhitneyu(a,b).pvalue))
r=pd.DataFrame(rows); r.round(4).to_csv(f"{ROOT}/results/M3/M3_GSE183464_AAA_vs_control.csv",index=False); print(r.round(3).to_string(index=False))
# within-AAA+ctrl correlation GZMK ~ IFN axis (n=14, descriptive)
z=L.loc[['CXCL9','CXCL10','IFNG']].sub(L.loc[['CXCL9','CXCL10','IFNG']].mean(1),axis=0).div(L.loc[['CXCL9','CXCL10','IFNG']].std(1),axis=0).mean()
print('Spearman GZMK vs IFN axis (all 14):', ss.spearmanr(L.loc['GZMK'],z))
