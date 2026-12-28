# Stress test of score overlap with highlighted genes and with the 101-gene set.
source("scripts/21_external.R")
orig=sets
extra=rbindlist(lapply(c("focus4","all101"),function(f){
 exclude=if(f=="focus4")targets else cands
 ss=lapply(orig,setdiff,exclude)
 stopifnot(min(lengths(ss))>=2,all(unlist(ss)%in%intersect(rownames(e),rownames(u))))
 run=analyze
 environment(run)=list2env(list(sets=ss),parent=environment(analyze))
 rbind(run(e,samp$case,'GSE7084',f),run(u,g2,'GSE202267',f))[family=='scores']
}))
extra[,n_genes:=lengths(strsplit(genes,';',fixed=TRUE))]
extra[,q_14:=p.adjust(p,'BH'),by=study]
wr(extra,'score_nonoverlap')
print(extra[study=='GSE7084'&target%in%show,.(normalization,target,genes,delta,p,q_14)])

