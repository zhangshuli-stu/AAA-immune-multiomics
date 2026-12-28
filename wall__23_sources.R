suppressPackageStartupMessages({library(data.table);library(Matrix)})
source('../scripts/00_sc_loader.R');PROC=normalizePath('../../reanalysis_GZMK/data/processed')
out='results/external'
keys=c("CCL5","MMP12","GZMK","PLAU")
rec=fread(file.path(out,"sc_recovered.tsv.gz"))[,lapply(.SD,sum),by=cell]
ly=c('CD3D','CD3E','CD3G','CD247','KLRD1','NKG7','KLRF1')
my=c('C1QA','C1QB','C1QC','CSF1R','CD68','CD14','FCN1','MS4A7','LST1')
stopifnot(!length(intersect(keys,c(ly,my))))
one=function(co){
 a=load_sc(co,region_keep=NULL);o=a$obs
 idx=match(o$cell,rec$cell);avail=grepl("^P237_|^P224_",o$patient)
 print(table(o$patient,!is.na(idx)))
 stopifnot(all(!is.na(idx)==avail))
 for(k in setdiff(keys,"MMP12")){
  ok=as.numeric(a$counts[k,avail])==rec[[k]][idx[avail]]
  print(c(co,k,length(ok),sum(!ok)));stopifnot(all(ok))
 }
 o[,cell_group:=fcase(grepl('^CD[48]|^NK$|^Other T/NK$|^Treg$',ct),'T/NK',grepl('^Mac |^Mono/Mac|^Monocyte$',ct),'Mono/Mac',ct%in%c("VSMC","Fibroblast","Endothelial"),'Vascular/stromal',ct=='B/Plasma','B/plasma',default='Other')]
 present=function(mark){v=intersect(mark,rownames(a$counts));print(v);stopifnot(length(v)>=7);Matrix::colSums(a$counts[v,,drop=FALSE]>0)}
 nl=present(ly);nm=present(my)
 o[,gate:=fcase(nl>=2&nm<2,'T/NK markers',nm>=2&nl<2,'Myeloid markers',default='exclude')]
 obs=rbindlist(lapply(keys,function(k){
 t=copy(o)
 if(k=="MMP12"){t[,reads:=rec$MMP12[idx]];t=t[!is.na(reads)]}else t[,reads:=as.numeric(a$counts[k,])]
 t[,sub:=fcase(ct=='Mac SPP1+ LAM','SPP1+ macrophages',grepl('^Mac |^Mono/Mac',ct),'Other macrophages',default='exclude')]
 fun=function(p)p[,.(ncells=.N,umi=sum(nCount),raw=sum(reads),positive=sum(reads>0)),by=.(patient,cohort,region,cell_group)]
 r=fun(t);r[,':='(gene=k,kind='lineage',total_umi_gene=sum(raw)),by=.(patient,cohort,region)]
 s=fun(t[sub!='exclude'][,cell_group:=sub]);s[,':='(gene=k,kind='macrophages',total_umi_gene=sum(raw)),by=.(patient,cohort,region)]
 b=fun(t[gate!='exclude'][,cell_group:=gate]);b[,':='(gene=k,kind='marker_gate',total_umi_gene=sum(raw)),by=.(patient,cohort,region)]
 rbind(r,s,b)
 }))
 obs[,':='(source_fraction=ifelse(total_umi_gene>0,raw/total_umi_gene,NA_real_),cpm=1e6*raw/umi,detect_fraction=positive/ncells)]
 obs
}
d=rbindlist(lapply(c('discovery','validation'),one));fwrite(d,file.path(out,'sc_source_donor.csv'))
q=d[region%in%c('aneurysm','center')]
stopifnot(uniqueN(q$patient)==15,uniqueN(q[,.(patient,region)])==15)
print(q[gene=='CCL5' & kind=='lineage',.(nc=sum(ncells)),by=.(cohort,cell_group)])
sm=q[,.(n=.N,n_with_gene=sum(total_umi_gene>0),median_cpm=median(cpm),med_fraction=median(source_fraction,na.rm=T),n_positive=sum(raw>0)),by=.(cohort,kind,cell_group,gene)]
fwrite(sm,file.path(out,'sc_source_summary.csv'))
compare=function(x,a,b,cut){
 u=merge(x[cell_group==a],x[cell_group==b],by=c('patient','region','cohort','gene'),suffixes=c('_A','_B'))[ncells_A>=cut&ncells_B>=cut]
 u[,':='(group_a=a,group_b=b,min_cells=cut,delta=log2(1+cpm_A)-log2(1+cpm_B))]
 u
}
diffs=rbindlist(lapply(c(10,20,50),function(th)rbindlist(list(compare(q,'T/NK','Mono/Mac',th),compare(q,'SPP1+ macrophages','Other macrophages',th),compare(q,'T/NK markers','Myeloid markers',th)))))
fwrite(diffs,file.path(out,'sc_paired_differences.csv'))
# Two-sided exact sign test on non-ties; multiplicity over four genes within each cohort, comparison and threshold.
z=diffs[,{
 a=sum(delta>0);b=sum(delta<0)
 list(n=.N,n_A_higher=a,n_B_higher=b,n_tied=.N-a-b,median_delta=median(delta),median_A=median(cpm_A),median_B=median(cpm_B),p=if(a+b)binom.test(a,a+b)$p.value else 1)
},by=.(cohort,group_a,group_b,min_cells,gene)]
z[,q:=p.adjust(p,'BH',n=4),by=.(cohort,group_a,min_cells)]
fwrite(z,file.path(out,'sc_paired_sign_test.csv'));print(z[min_cells==20,.(cohort,group_a,gene,n,n_A_higher,n_B_higher,n_tied,median_delta,q)],digits=3)
# Only the three patients with paired center/proximal specimens qualify for the descriptive regional comparison.
a=d[grepl('^P224_',patient)&kind=='lineage']
y=merge(a[region=='center'],a[region=='prox'],by=c("patient","gene","cell_group"),suffixes=c('_center','_prox'))
stopifnot(uniqueN(y$patient)==3)
y[,eligible:=ncells_center>=20&ncells_prox>=20];y[,delta:=log2(1+cpm_center)-log2(1+cpm_prox)]
fwrite(y,file.path(out,'sc_center_prox.csv'))
writeLines(capture.output(sessionInfo()),"logs/23_session.txt")
