# Run from P0_261226. Read-only reuse of the exact original reference and nu-SVR functions.
P=normalizePath(".."); R=file.path(P,"results_realigned47472")
source("../scripts/00_sc_loader.R");PROC=normalizePath("../../reanalysis_GZMK/data/processed")
suppressPackageStartupMessages(library(e1071))
bulk=readRDS(file.path(R,"P3_bulk_cohorts_realigned47472.rds"))
cohorts_use=c("GSE232911","GSE57691","GSE47472","GSE183464","GSE98278")
lines=readLines("../scripts/06_deconvolution_meta_and_ml_shap.R")
block=function(x,y)eval(parse(text=lines[grep(x,lines)[1]:(grep(y,lines)[1]-1)]),envir=.GlobalEnv)
if(!file.exists("data/reference.rds")){
 block("^sc_disc <-","^bulk <-")
 block("^common_bulk_genes <-","^X_sig <-")
 stopifnot(length(sig_genes)==470,setequal(sig_genes,readLines(file.path(R,"04_signature_genes_470.txt"))))
 saveRDS(ref_mat[sig_genes,cts_ref], "data/reference.rds")
 rm(sc_disc,sc_val);gc()
}
ref=readRDS("data/reference.rds")
block("^deconv_svr <-","^deconv_list <-")
overlap=sort(intersect(rownames(ref),fread(file.path(R,"37_candidate_gene_summary.csv"))$gene))
print(overlap);stopifnot(length(overlap)==10)
writeLines(overlap,"results/markers_removed.txt")
orig=fread(file.path(R,"04_bulk_deconvolution_5cohorts.csv"))
for(key in c("baseline","remove10",overlap)){
 drop=switch(key,baseline=character(),remove10=overlap,key)
 sig_genes=setdiff(rownames(ref),drop)
 X_sig=scale(ref[sig_genes,])
 fn=paste0("data/fraction_",key,".rds")
 if(file.exists(fn))next
 cat(format(Sys.time()),key,length(sig_genes),"\n")
 dc=rbindlist(lapply(cohorts_use,function(n){
  E=bulk[[n]]$E
  m=copy(bulk[[n]]$meta)
  r=merge(m,deconv_svr(E),by="sample",sort=FALSE)
  r[,cohort:=n];r
 }),fill=T)
 stopifnot(nrow(dc)==398,!anyDuplicated(dc[,.(sample,cohort)]))
 for(j in colnames(ref)){
  a1=dc[[j]];b1=orig[dc,on=.(sample,cohort)][[j]]
  dev=max(abs(a1-b1))
  if(key=="baseline") stopifnot(dev<1e-6)
  fwrite(data.table(model=key,state=j,max_abs_delta=dev,median_abs_delta=median(abs(a1-b1)),rho=cor(a1,b1,method="spearman")), "results/fraction_qc.csv",append=TRUE)
 }
 saveRDS(dc,fn)
}
writeLines(capture.output(sessionInfo()),"logs/session_R.txt")
