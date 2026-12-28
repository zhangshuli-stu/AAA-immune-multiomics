"""helper: marker scores + top DE per leiden cluster (used to set annotation map in M1_02)"""
import scanpy as sc, pandas as pd, sys
pd.set_option('display.width',300); pd.set_option('display.max_columns',40)
a=sc.read_h5ad(sys.argv[1])
mk={'T':['CD3D','CD3E','TRAC'],'CD4':['CD4','IL7R'],'CD8':['CD8A','CD8B'],'NK':['NKG7','GNLY','KLRD1'],'B':['MS4A1','CD79A'],'Plas':['MZB1','JCHAIN'],
'Mono':['CD14','S100A8','VCAN','FCN1'],'Mac':['CD68','C1QA','C1QB','CD163'],'DC':['CD1C','CLEC10A','LAMP3'],'Mast':['TPSAB1','CPA3'],'Neut':['CSF3R','FCGR3B','CXCR2'],
'EC':['PECAM1','VWF'],'Fib':['DCN','LUM','COL1A1'],'SMC':['ACTA2','MYH11','TAGLN'],'Prol':['MKI67','TOP2A'],'Epi':['KRT8','KRT18','KRT19','EPCAM'],'pDC':['LILRA4','IRF7']}
df=sc.get.obs_df(a,keys=[g for v in mk.values() for g in v if g in a.var_names]+['leiden'])
m=df.groupby('leiden',observed=True).mean()
s=pd.DataFrame({k:m[[g for g in v if g in m]].mean(1) for k,v in mk.items()})
q=a.obs.groupby('leiden',observed=True).agg(n=('patient','size'),genes=('n_genes_by_counts','median'),ctrl=('group',lambda x:(x=='Control').mean()))
print(pd.concat([s.round(2),q.round(2)],axis=1))
sc.tl.rank_genes_groups(a,'leiden',method='wilcoxon')
r=pd.DataFrame(a.uns['rank_genes_groups']['names']).head(10)
for c in r.columns: print(c,' '.join(r[c]))
