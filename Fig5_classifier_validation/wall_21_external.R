# Additional cohorts, analysed separately. Run within P0_261226.
suppressPackageStartupMessages({library(limma);library(data.table);library(org.Hs.eg.db)})
out='results/external';dir.create(out,showWarnings=FALSE)
d='data/external';wr=function(x,s)fwrite(x,file.path(out,paste0(s,'.csv')))
meta=readLines(file.path(d,'gsm7084.txt'))
i=grep('^\\^SAMPLE',meta)
samp=rbindlist(lapply(seq_along(i),function(j){
 v=meta[i[j]:(if(j==length(i))length(meta) else i[j+1]-1)]
 take=function(pattern)sub('^.* = ','',grep(pattern,v,value=T)[1])
 data.table(id=take('^\\^SAMPLE'),title=take('^!Sample_title'),sex=take('Sex = '),age=as.numeric(take('Age \\(years\\)')),rin=as.numeric(take('RIN|Integrity Number = ')),platform=take('^!Sample_platform_id'))
}))[platform=='GPL2507'&!grepl('pool',title,ignore.case=T)]
samp[,case:=!grepl('^Control',title)]
stopifnot(nrow(samp)==13,sum(samp$case)==6)
p=fread(file.path(d,'GPL2507_platform.tsv.gz'));stopifnot(nrow(p)==47293,!anyDuplicated(p$ID))
raw=sapply(samp$id,function(id){
 z=fread(file.path(d,'GSE7084',paste0(id,'.txt.gz')));stopifnot(setequal(p$ID,z$ID_REF),!anyDuplicated(z$ID_REF))
 z$VALUE[match(p$ID,z$ID_REF)]
})
stopifnot(all(is.finite(raw)),min(raw)>0)
samp[,':='(median_raw=apply(raw,2,median),q95_raw=apply(raw,2,quantile,.95))]
p[,ref:=sub('[.].*$','',GB_ACC)]
sel=unique(p[SequenceSource=='RefSeq'&nzchar(ref),ref])
mp=as.data.table(AnnotationDbi::select(org.Hs.eg.db,keys=sel,keytype='REFSEQ',columns='SYMBOL'))
mp=unique(mp[!is.na(SYMBOL)]);mp=mp[,if(uniqueN(SYMBOL)==1) .(gene=SYMBOL[1]),by=REFSEQ]
p[,gene:=mp$gene[match(ref,mp$REFSEQ)]]
p[SequenceSource!='RefSeq',gene:=NA_character_]
cands=fread('../results_realigned47472/37_candidate_gene_summary.csv')$gene
axes=fread('results/Fig3_models.csv')[model=='Disjoint'&layer=='Media']
sets=setNames(strsplit(axes$genes,';',fixed=TRUE),axes$axis)
targets=c('CCL5','MMP12','GZMK','PLAU');show=c('LAM_Genetic_Axis','ECM_Proteolysis','Adaptive_GZMK_GZMA',targets)
pr=p[gene%in%c(cands,unlist(sets))];wr(pr,'probe_map_7084')
v=log2(raw);v=normalizeBetweenArrays(v,method='quantile')
agg=function(v){
 ix=which(!is.na(p$gene));limma::avereps(v[ix,,drop=FALSE],ID=p$gene[ix])
}
e=agg(v);samp[,median_correlation:=apply(cor(e,method='spearman'),2,function(x)median(x[x<1]))]
wr(samp,'samples_7084')
x=fread(file.path(d,'GSE202267_GEO_TAA_AAA_readcounts.csv.gz'))
cols=grep('^(Control|AAA)[1-4]$',names(x),value=T)
stopifnot(length(cols)==8,nrow(x)>20000)
x=x[!duplicated(Gene)&!duplicated(Gene,fromLast=T)&!is.na(Gene)&nzchar(Gene)]
Y=as.matrix(x[,..cols]);rownames(Y)=x$Gene;stopifnot(all(is.finite(Y)),all(Y>=0))
g2=grepl('^AAA',cols);lib=colSums(Y);co=fread('../results_realigned47472/37_candidate_gene_summary.csv')
# Median of ratios on genes observed in all eight samples. No outcome-dependent filtering.
nz=Y[rowSums(Y==0)==0,,drop=FALSE];sf=apply(nz/exp(rowMeans(log(nz))),2,median);sf=sf/exp(mean(log(sf)))
u=log2(sweep(Y,2,sf,'/')+1)
wr(data.table(id=cols,case=g2,reads=lib,sf=sf,n_detected=colSums(Y>0),median_correlation=apply(cor(u,method='spearman'),2,function(x)median(x[x<1]))),'samples_202267')
print(samp);print(c(dim(e),dim(u)));print(p[gene%in%targets,.(ID,gene)])
print(lapply(sets,function(s)setdiff(s,intersect(rownames(e),rownames(u)))))
# Per-cohort labels are permuted over the complete donor set. Separate families for 7 scores and 101 genes.
analyze=function(E,g,key,mode){
 gs=lapply(sets,intersect,rownames(E))
 Z=t(scale(t(E)));Z[!is.finite(Z)]=NA_real_
 sc=t(sapply(gs,function(j)colMeans(Z[j,,drop=FALSE],na.rm=T)))
 gene=Z[intersect(cands,rownames(Z)),,drop=F]
 zz=rbind(sc,gene)
 S=combn(length(g),sum(g))
 w=matrix(-1/sum(!g),length(g),ncol(S));w[cbind(as.vector(S),rep(seq_len(ncol(S)),each=sum(g)))]=1/sum(g)
 ranks=t(apply(zz,1,rank,na.last='keep',ties.method='average'))
 test=function(z){
  d=rowMeans(z[,g,drop=FALSE])-rowMeans(z[,!g,drop=FALSE])
  a=z%*%w
  rowMeans(abs(a)>=abs(d)-1e-9)
 }
 a=rowMeans(zz[,g,drop=FALSE]);b=rowMeans(zz[,!g,drop=FALSE]);delta=a-b
 r=data.table(study=key,normalization=mode,target=rownames(zz),family=ifelse(rownames(zz)%in%names(sets),'scores','genes'),aa=sum(g),ctrl=sum(!g),mean_AAA=a,mean_control=b,delta=delta,n_perm=ncol(w),p=test(zz),rank_p=test(ranks))
 r[,q:=p.adjust(p,'BH',n=if(family[1]=='genes')101 else 7),by=family]
 r[,genes:=c(vapply(gs,paste,collapse=';',FUN.VALUE=character(1)),rownames(gene))]
 r[,detect_n:=c(rep(NA_integer_,7),if(key=='GSE202267')rowSums(Y[rownames(gene),,drop=F]>0) else rep(NA_integer_,nrow(gene)))]
 if(mode=='main'){
  pattern=rbind(sc,E[intersect(targets,rownames(E)),,drop=F]);per=as.data.table(t(pattern));per[,':='(sample=colnames(E),case=g)]
  wr(per,paste0('observations_',key))
 }
 r
}
res=rbindlist(list(analyze(e,samp$case,'GSE7084','main'),analyze(agg(normalizeBetweenArrays(log2(raw),method='scale')),samp$case,'GSE7084','median_scale'),analyze(u,g2,'GSE202267','main'),analyze(log2(sweep(Y,2,lib/1e6,'/')+1),g2,'GSE202267','log_CPM')))
wr(res,'external_all');print(res[target%in%show&normalization=='main',.(study,target,delta,p,q,rank_p)],digits=4)
print(res[target%in%show&normalization!='main',.(study,target,delta,p)],digits=3)
wr(res[target%in%show],'external_focus')
writeLines(capture.output(sessionInfo()),'logs/21_session.txt')
