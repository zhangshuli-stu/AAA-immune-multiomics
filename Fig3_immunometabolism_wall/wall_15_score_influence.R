# Leave out each remaining LAM/ECM score component in turn. Keep the 452-gene deconvolution unchanged.
source("scripts/14_score_composition.R")
sens=rbindlist(lapply(c("LAM_Genetic_Axis","ECM_Proteolysis"),function(target){
 rbindlist(lapply(axes[[target]],function(g){
  # For every perturbation the six other scores are unchanged. Use their original p values in the family.
  a=axes;a[[target]]=setdiff(a[[target]],g)
  fit=solve_one;env=new.env(parent=environment(fit));env$axes=a;environment(fit)=env
  rbindlist(lapply(c("crude","flexible"),function(mm){
   rr=fit(target,mm)
   fam=out[axis!=target&model==mm];d=rbindlist(list(rr,fam),fill=T)
   stopifnot(nrow(d)==21)
   d[,q:=p.adjust(p,'BH'),by=layer]
   d[axis==target][,':='(deleted=g,remaining=paste(a[[target]],collapse=';'))]
  }))
 }))
}))
fwrite(sens,'results/Fig3_leave_one_gene_out.csv')
print(sens[,.(n=.N,min_beta=min(beta),max_beta=max(beta),min_q=min(q),max_q=max(q),singular=sum(singular)),by=.(axis,model,layer)][layer%in%c("Interaction","Media")],digits=4)
print(sens[deleted=='MMP12',.(layer,model,beta,q)],digits=4)
