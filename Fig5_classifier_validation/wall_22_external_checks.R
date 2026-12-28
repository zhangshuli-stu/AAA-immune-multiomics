source("scripts/21_external.R")
library(e1071)
ref=readRDS('data/reference.rds')
src=readLines('../scripts/06_deconvolution_meta_and_ml_shap.R')
eval(parse(text=src[grep('^deconv_svr <-',src)[1]:(grep('^deconv_list <-',src)[1]-1)]))
Z=t(scale(t(e)));obs=as.matrix(fread('results/external/observations_GSE7084.csv')[,names(sets),with=F])
A=cbind(obs,t(Z[intersect(cands,rownames(Z)),]))
stopifnot(all(is.finite(A)),nrow(A)==13)
g=as.numeric(samp$case); clinical=model.matrix(~age+sex+rin,samp)[,-1]
fit_batch=function(z,X,name){
 X=cbind(int=1,AAA=g,X);stopifnot(qr(X)$rank==ncol(X))
 V=solve(crossprod(X));H=V%*%t(X);b=H%*%z;h=rowSums(X*t(H));r=(z-X%*%b)/(1-h)
 df=nrow(X)-ncol(X);s=sqrt(colSums((r*H[2,])^2));ci=qt(.975,df)*s
 loo=sapply(1:nrow(X),function(i)lm.fit(X[-i,,drop=F],z[-i,,drop=F])$coefficients[2,])
 ans=data.table(model=name,target=colnames(z),beta=b[2,],lo=b[2,]-ci,hi=b[2,]+ci,p=2*pt(-abs(b[2,]/s),df),df=df,max_hat=max(h),vif=sum((g-mean(g))^2)*V[2,2],loo_min=apply(loo,1,min),loo_max=apply(loo,1,max))
 ans[,family:=ifelse(target%in%names(sets),'scores','genes')]
 ans[,q:=p.adjust(p,"BH",n=if(family[1]=='genes')101 else 7),by=family];ans
}
D=list()
for(refmode in c("genes","scores")){
 exclude=if(refmode=='genes')cands else unique(c(cands,unlist(sets)))
 sig_genes=intersect(rownames(e),setdiff(rownames(ref),exclude));X_sig=scale(ref[sig_genes,]);dc=deconv_svr(e)
 stopifnot(identical(dc$sample,samp$id),length(sig_genes)>320)
 cat(refmode,length(sig_genes),"markers\n")
 dc[,n_markers:=length(sig_genes)];wr(dc,paste0('fractions_7084_',refmode))
 m=as.matrix(dc[,.(VSMC,Mac_C1Q_Res,CD8_GZMK)])
 print(apply(m,2,sd))
 D[[refmode]]=fit_batch(A,scale(m),'composition')[family==refmode]
}
checks=rbindlist(c(list(fit_batch(A,matrix(numeric(),nrow=13,ncol=0),'crude'),fit_batch(A,clinical,'age_sex_RIN')),D))
wr(checks,'GSE7084_HC3')
print(checks[target%in%show,.(model,target,beta,lo,hi,q,loo_min,loo_max,vif)],digits=3)
# Sex-stratified exact test of sex-adjusted case coefficients.
idx=split(seq_along(g),samp$sex)
groupings=lapply(idx,function(j)combn(j,sum(g[j]),simplify=F))
allcomb=expand.grid(lapply(groupings,seq_along))
W=sapply(seq_len(nrow(allcomb)),function(j){
 z=rep(0,13);for(k in 1:2)z[groupings[[k]][[allcomb[j,k]]]]=1
 h=model.matrix(~z+samp$sex);solve(crossprod(h),t(h))[2,]
})
X=model.matrix(~g+samp$sex);val=solve(crossprod(X),t(X))[2,]%*%A
perm=t(A)%*%W
st=data.table(target=colnames(A),beta=as.numeric(val),p=rowMeans(abs(perm)>=abs(as.numeric(val))-1e-10),n_assign=ncol(W))
st[,family:=ifelse(target%in%names(sets),"scores","genes")];st[,q:=p.adjust(p,'BH',n=if(family[1]=='genes')101 else 7),by=family]
wr(st,'GSE7084_stratified');print(st[target%in%show],digits=3)
# A score that omits MMP12 cannot be high simply because it contains MMP12.
loo=rbindlist(lapply(names(sets)[names(sets)%in%show],function(ax) rbindlist(lapply(sets[[ax]],function(gene){
 s=colMeans(Z[setdiff(sets[[ax]],gene),]);a=mean(s[samp$case])-mean(s[!samp$case])
 d=combn(13,6,FUN=function(i)mean(s[i])-mean(s[-i]))
 data.table(axis=ax,dropped=gene,delta=a,p=mean(abs(d)>=abs(a)-1e-9))
}))))
loo[,q_all_deletions:=p.adjust(p,'BH')];wr(loo,'GSE7084_score_deletions');print(loo[dropped%in%targets])

