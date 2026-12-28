"""Extract four rows before intersection of the single-cell gene sets."""
from pathlib import Path
import gzip,csv,re,numpy as np
out=Path('results/external')
root=Path('../../reanalysis_GZMK/data/raw')
keys=['MMP12','CCL5','GZMK','PLAU']
pat=dict(zip('22L002257 22L002258 MUC14320 MUC14322 MUC22896 MUC22897 MUC22898 MUC22899'.split(),'44112233'))
with (out/'sc_feature_coverage.csv').open('w') as f,gzip.open(out/'sc_recovered.tsv.gz','wt') as g:
 qc=csv.writer(f);qc.writerow(['series','library','features']+keys)
 w=csv.writer(g,delimiter='\t',lineterminator='\n');w.writerow(['cell']+keys)
 for s in ['GSE166676','GSE226492','GSE237230','GSE224587']:
  for p in sorted((root/s).glob('GSM*es.tsv.gz')):
   if 'barcodes' in p.name:continue
   lib=re.split('[._](features|genes).tsv',p.name)[0]
   features=[l.split('\t')[1].strip() for l in gzip.open(p,'rt')]
   qc.writerow([s,lib,len(features)]+[features.count(k) for k in keys])
   if 'MMP12' not in features:continue
   assert all(features.count(k)==1 for k in keys)
   rows={features.index(k)+1:i for i,k in enumerate(keys)}
   prefix=('P237_AAA_'+pat[lib.split('_')[1]]) if s=='GSE237230' else lib
   bc=[prefix+'_'+l.strip() for l in gzip.open(p.with_name(lib+'_barcodes.tsv.gz'),'rt')]
   m=np.zeros((len(bc),len(keys)),dtype=np.int64)
   regex=re.compile(rb'^('+b'|'.join(str(n).encode() for n in rows)+rb')[ \t]+(\d+)[ \t]+(\d+)',re.M)
   with gzip.open(p.with_name(lib+'_matrix.mtx.gz')) as h:
    line=next(h)
    while line.startswith(b'%'):line=next(h)
    n,b,nnz=map(int,line.split());assert n==len(features) and b==len(bc)
    lines=0
    while buf:=h.read(2**20):
     buf+=h.readline();lines+=buf.count(b'\n')
     for r,j,x in regex.findall(buf):m[int(j)-1,rows[int(r)]]+=int(x)
    assert lines==nnz
   print(lib,len(bc),m.sum(axis=0),flush=True)
   w.writerows([cell,*v] for cell,v in zip(bc,m))

