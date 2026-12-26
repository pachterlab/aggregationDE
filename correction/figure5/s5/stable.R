# Sensitivity to loss of precision in 1-(1-p)^m and the extreme tails
# of first-level Lancaster tests. Keep every hypothesis and original filter.
source('s5.R')
fits=readRDS(paste0(prefix,'wald.rds'))
tx=read.delim('build/transcripts.tsv')
txg=sub('\\..*$','',tx$gene)
tr=fits$tr;gg=fits$gene
idx=split(seq_len(nrow(tr)),txg[match(tr$target_id,tx$tx)])
ll=function(logpv,w){
 ok=is.finite(w)&w>0&!is.na(logpv)
 if(!any(ok))return(NA_real_)
 if(sum(ok)==1)return(logpv[ok])
 vals=qgamma(logpv[ok],shape=w[ok]/2,scale=2,lower.tail=FALSE,log.p=TRUE)
 pchisq(sum(vals),sum(w[ok]),lower.tail=FALSE,log.p=TRUE)
}
lwp=function(d){
 z=abs(d$b/d$se_b)
 stopifnot(isTRUE(all.equal(d$pval,2*pnorm(-z),tolerance=1e-13)))
 log(2)+pnorm(z,lower.tail=FALSE,log.p=TRUE)
}
lt=lwp(tr)
lsidak=function(z){
 z=z[!is.na(z)]
 if(length(z)==0)return(NA_real_)
 lp=min(z)
 if(lp< -600)return(lp+log(length(z)))
 log(-expm1(length(z)*log1p(-exp(lp))))
}
probs=list(Gene=setNames(lwp(gg),sub('\\..*$','',gg$target_id)),
       Sidak=vapply(idx,function(j)lsidak(lt[j]),numeric(1)),
       Tx=vapply(idx,function(j)ll(lt[j],tr$mean_obs[j]),numeric(1)))
res=list()
for(mode in c('stock','fixed')){
 g0=read.csv(paste0('../results/',mode,'_2018_genes.csv'))
 tc=readRDS(paste0('../results/',mode,'_2018_features.rds'))
 ti=which(tc$g!='multi');gi=split(ti,tc$g[ti])
 stopifnot(!any(tc$p==0,na.rm=TRUE))
 probs$TCC=vapply(gi,function(j){
   w=log1p(tc$means[j])
   if(sum(w)==0)return(NA_real_)
   ll(log(tc$p[j]),w/sum(w))
  },numeric(1))
 for(method in names(probs)){
  logp=unname(probs[[method]][x$gene])
  wt=g0$weight
  ok=!is.na(logp)&wt>0
  quant=qgamma(logp,wt/2,scale=2,lower.tail=FALSE,log.p=TRUE)
  agg=vapply(ix,function(j){
    l=j[ok[j]]
    if(!length(l))return(NA_real_)
    if(length(l)==1)return(logp[l])
    pchisq(sum(quant[l]),sum(wt[l]),lower.tail=FALSE,log.p=TRUE)
  },numeric(1))
  original=read.csv(paste0('results/',mode,'_',method,'.csv.gz'))
  origp=if(method=='TCC')g0$p else x[[method]]
  stopifnot(all(is.na(origp)==is.na(logp)),!any(!is.finite(logp[!is.na(logp)])))
  calls=p.adjust(exp(logp),'BH')<.05
  cl=phyper(vapply(ix,function(j)sum(calls[j],na.rm=TRUE),numeric(1))-1,sum(calls[giant],na.rm=TRUE),N-sum(calls[giant],na.rm=TRUE),a$size,lower.tail=FALSE)<.05/M
  stopifnot(all(cl==(original$bonf<.05)))
  pert_orig=!is.na(original$perturbation)&original$perturbation<.05
  pert_stable=!is.na(agg)&agg<log(.05/sum(!is.na(agg)))
  pert_all=!is.na(agg)&agg<log(.05/M)
  for(filter in c('immune','immune_full')){
   zz=S5(pert_stable,a[[filter]])
   za=S5(pert_all,a[[filter]])
   res[[length(res)+1]]=data.frame(mode,method,filter,zeros=sum(origp==0,na.rm=TRUE),
    changes=sum(pert_orig!=pert_stable),n=zz[1],im=zz[2],p=zz[5],prop=zz[3],
    classical_prop=mean(a[[filter]][cl]),all8390=za[1],all8390_im=za[2],all8390_p=za[5])
  }
 }
}
v=do.call(rbind,res)
print(v[v$filter=='immune',],digits=4,row.names=FALSE)
write.csv(v,'results/precision.csv',row.names=FALSE)
