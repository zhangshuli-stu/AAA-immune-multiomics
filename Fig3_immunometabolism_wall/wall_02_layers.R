suppressPackageStartupMessages({library(data.table);library(lmerTest)})
src=readLines("../scripts/05b_summarize_metab_and_gse232911.R")
eval(parse(text=src[grep("^axes <- list",src)[1]:(grep("^for .nm in names",src)[1]-1)]))
g=fread("../results/03_GSE232911_multi_axis_scores.csv")
co=readRDS("../results_realigned47472/P3_bulk_cohorts_realigned47472.rds")$GSE232911
E=co$E[,g$sample]
missing=setdiff(unlist(axes),rownames(E))
print(missing);stopifnot(nrow(g)==246,uniqueN(g$patient)==89,identical(missing,"LDAH"))
axes=lapply(axes,intersect,rownames(E))
z=t(scale(t(E[unique(unlist(axes)),])))
g[,layer:=factor(tunica,c("Media","Adventitia"))]
g[,group:=factor(group,c("Control","AAA"))]
g[,site:=interaction(patient,thrombus,drop=TRUE)]
ids=c("LAM_Genetic_Axis","ECM_Proteolysis")
stopifnot(setequal(intersect(axes[[ids[1]]],axes[[ids[2]]]),c("SPP1","PLAU")))
tests=list(Original=character(),No_SPP1="SPP1",No_PLAU="PLAU",Disjoint=c("SPP1","PLAU"),Disjoint_site_RE=c("SPP1","PLAU"),Disjoint_covered=c("SPP1","PLAU"),Disjoint_free=c("SPP1","PLAU"))
run=function(k){
 d=copy(g)
 if(k=="Disjoint_covered") d=d[group=="Control" | thrombus=="Thrombus-covered"]
 if(k=="Disjoint_free")d=d[group=="Control" | thrombus=="Thrombus-free"]
 re=if(k=="Disjoint_site_RE")"(1|patient)+(1|site)" else "(1|patient)"
 rbindlist(lapply(names(axes),function(ax){
  genes=setdiff(axes[[ax]],tests[[k]])
  d[,value:=colMeans(z[genes,sample,drop=FALSE])]
  if(k=="Original")stopifnot(max(abs(d$value-d[[ax]]))<1e-8)
  solvefit=function(rhs,pattern){
   f=suppressMessages(lmer(as.formula(paste("value ~",rhs,"+",re)),d))
   a=coef(summary(f));a=a[grep(pattern,rownames(a)),,drop=F];qtv=qt(.975,a[,3])
   data.table(term=rownames(a),beta=a[,1],lo=a[,1]-qtv*a[,2],hi=a[,1]+qtv*a[,2],p=a[,5],singular=isSingular(f),convergence=length(f@optinfo$conv$lme4$messages)==0)
  }
  r=rbind(solvefit("layer+layer:group","AAA$"),solvefit("group*layer",":"))
  stopifnot(nrow(r)==3)
  r[,layer:=fcase(grepl("^layerMedia",term),"Media",grepl("^layerAdventitia",term),"Adventitia",default="Interaction")]
  r[,':='(axis=ax,model=k,samples=nrow(d),donors=uniqueN(d$patient),genes=paste(genes,collapse=";"))];r
 }))
}
r=rbindlist(lapply(names(tests),run)); r[,q:=p.adjust(p,'BH'),by=.(model,layer)]
orig=fread("../results/03_GSE232911_layer_interaction_LMM.csv")[analysis=="main"&model=="M1"]
u=merge(r[model=="Original"],orig,by=c("axis","layer"))
stopifnot(nrow(u)==21,max(abs(u$beta.x-u$beta.y))<1e-5,max(abs(u$fdr-u$q))<1e-4)
fwrite(r,"results/Fig3_models.csv")
a=r[axis%in%ids & layer=="Interaction",.(axis,model,beta,lo,hi,p,q,donors,singular,convergence)]
print(a,digits=4);fwrite(a,"results/Fig3_interactions.csv")
# One independent contrast per donor, equally weighted across available sites. Welch test across donors.
ss=rbindlist(lapply(c("Original","Disjoint"),function(k)rbindlist(lapply(names(axes),function(ax){
 d=copy(g);genes=setdiff(axes[[ax]],tests[[k]])
 d[,value:=colMeans(z[genes,sample,drop=FALSE])]
 t=dcast(d,patient+group~layer,value.var="value",fun.aggregate=mean)
 t[,':='(delta=Adventitia-Media,model=k,axis=ax)];t
}))))
fwrite(ss,"results/Fig3_paired_scores.csv")
ww=ss[,{
 a=delta[group=="AAA"];b=delta[group=="Control"];test=t.test(a,b)
 list(beta=mean(a)-mean(b),lo=test$conf.int[1],hi=test$conf.int[2],p=test$p.value,n_aaa=length(a),n_control=length(b))
},by=.(axis,model)];ww[,q:=p.adjust(p,"BH"),by=model]
fwrite(ww,"results/Fig3_equal_donor.csv");print(ww[axis%in%ids],digits=4)
