# Reuse original cohort preparation, including joint GPL10558 normalization, and pool w/ original formula.
library(data.table);library(limma)
P=normalizePath("..");R=file.path(P,"results_realigned47472");RAW=normalizePath("../../reanalysis_GZMK/data/raw/bulk")
orig=readLines("../scripts/37_candidate_genes_composition_adjusted.R")
stopifnot(startsWith(orig[29],"fit <-"),startsWith(orig[35],"M <-"))
doLines=function(ids)eval(parse(text=orig[ids]),envir=.GlobalEnv)
doLines(c(7:13,20:25,29:35))
hits=readLines("results/markers_removed.txt")
old=fread(file.path(R,"37_candidate_gene_meta.csv"))
parts=list(); perf=list();perco=list()
for(key in c('baseline','remove10',hits)){
 dc=readRDS(paste0('data/fraction_',key,'.rds'))
 doLines(c(14:17,26:27))
 # Leave out each marker; all affected fractions and all models re-fitted
 doLines(36)
 if(key=='baseline'){
  v=merge(res,old,by=c("gene","model"));stopifnot(nrow(v)==808,max(abs(v$b.x-v$b.y))<1e-6,max(abs(v$fdr.x-v$fdr.y))<1e-6)
 }
 if(key%in%c('baseline','remove10')){
  perco[[key]]=rbindlist(lapply(CO,function(n){
   u=fit(D[[n]],ADJ);data.table(gene=CAND,cohort=n,b=u$b[CAND],se=u$se[CAND],reference=key)
  }))
 }
 parts[[key]]=copy(res)[,reference:=key]
}
all=rbindlist(parts)
loo=all[(gene==reference & gene%in%hits)|(!gene%in%hits & reference=="baseline")]
stopifnot(nrow(loo)==808)
loo[,':='(fdr=p.adjust(p,'BH'),fdr_hk=p.adjust(p_hk,'BH')),by=model];loo[,reference:="leave_self_out"]
r=rbind(all[reference%in%c('baseline','remove10')],loo)
r[,':='(hk_lo=b-qt(.975,k-1)*abs(b/qt(p_hk/2,k-1)),hk_hi=b+qt(.975,k-1)*abs(b/qt(p_hk/2,k-1)),marker=gene%in%hits)]
r[,cmp:=fcase(grepl('^sharedctrl',model),'sharedctrl_crude',grepl('^no47472',model),'no47472_crude',default='crude')]
u=r[model==cmp,.(gene,reference,cmp,crude=b,crude_fdr=fdr)]
r=merge(r,u,by=c('gene','reference','cmp'))
r[,retained:=crude_fdr<.05&fdr<.05&sign(crude)==sign(b)]
counts=r[,.(n=.N,signif=sum(fdr<.05),retained=sum(retained),HK_pass=sum(fdr_hk<.05),HK_min=min(fdr_hk)),by=.(reference,model)]
fwrite(r,"results/Fig5_meta.csv");fwrite(counts,"results/Fig5_counts.csv")
fwrite(rbindlist(perco),"results/Fig5_per_cohort.csv")
fwrite(all[model=='adjusted'&reference%in%hits],"results/Fig5_single_deletions.csv")
w=r[model=="adjusted"&gene%in%c("GZMK","GZMA","CCL5","CXCL10","MMP12","PLAU"),.(gene,reference,crude,b,lo,hi,fdr,fdr_hk,n_same,retained)]
fwrite(w,"results/Fig5_focus.csv");print(w,digits=4);print(counts[model=="adjusted"])
print(r[model=="adjusted"&retained==TRUE,.(genes=paste(gene,collapse=', ')),by=reference])
