suppressPackageStartupMessages(library(aggregation))
stopifnot(as.character(packageVersion('aggregation'))=='1.0.1')
args=commandArgs(TRUE)
nB=if(length(args))as.integer(args[1])else 30L
prefix=if(nB==30L)"results/" else paste0("build/n",nB,"_",if(length(args)>1)paste0(args[2],"_")else "")
offset=if(length(args)>1)as.integer(args[2])else 0L
x=readRDS(paste0(prefix,"genes.rds"))
a=read.csv('../results/terms.csv')[,1:5]; a$immune=as.logical(a$immune);a$immune_full=as.logical(a$immune_full)
f=gzfile('../results/annotation.tsv.gz',open='rt')
b=read.delim(f,header=FALSE)
close(f)
stopifnot(identical(b$V1,a$id),nrow(a)==8390, sum(a$immune)==71,sum(a$immune_full)==102)
ix=lapply(strsplit(b$V2,',',fixed=TRUE),match,table=x$gene)
stopifnot(!anyNA(unlist(ix)),all(lengths(ix)==a$size))
M=nrow(a);N=max(a$size)
giant=ix[[which.max(a$size)]]
# Compute the weighted Lancaster upper tail using aggregation 1.0.1's per-gene
# statistic once for each gene. Compute the sum and the reference df for each GO term.
pert=function(p,w){
 keep=!is.na(p)&w>0
 t=qgamma(p,shape=w/2,scale=2,lower.tail=FALSE)
 ans=vapply(ix,function(ii){
   jj=ii[keep[ii]]
   if(!length(jj))return(NA_real_)
   if(length(jj)==1)return(p[jj])
   pchisq(sum(t[jj]),sum(w[jj]),lower.tail=FALSE)
 },numeric(1))
 test=unique(c(round(seq(1,M,length.out=150)),which(a$immune_full),which.max(a$size)))
 ref=vapply(test,function(i)lancaster(p[ix[[i]]],w[ix[[i]]]),numeric(1))
 stopifnot(isTRUE(all.equal(ref,ans[test],tolerance=1e-12)))
 p.adjust(ans,'bonferroni')
}
S5=function(terms,filter){
  Q=sum(filter); n=sum(terms);z=sum(terms&filter)
  tab=matrix(c(z,n-z,Q-z,M-Q-n+z),nrow=2)
  p=fisher.test(tab,alternative='greater')$p.value
  stopifnot(abs(p-phyper(z-1,Q,M-Q,n,lower.tail=FALSE))<1e-11)
  c(n=n,hits=z,fraction=z/n,fold=(z/n)/(Q/M),p=p)
}
report=list();checks=list();original=read.csv('../results/figure5a_reconstructed.csv')
for(mode in c('stock','fixed')){
 g0=read.csv(paste0('../results/',mode,'_2018_genes.csv'))
 stopifnot(identical(x$gene,g0$gene))
 for(method in c('Gene','Sidak','Tx','TCC')){
  if(method=='TCC'){
    tt=read.csv(paste0('../results/',mode,'_2018_terms.csv'))
    stopifnot(identical(a$id,tt$id))
    p=g0$p;q=g0$q
  }else{
    p=x[[method]];q=x[[paste0(method,'_q')]]
  }
  ok=!is.na(q)&q<.05;K=sum(ok[giant])
  h=vapply(ix,function(j)sum(ok[j]),numeric(1))
  raw=phyper(h-1,K,N-K,a$size,lower.tail=FALSE)
  adjusted=p.adjust(raw,'bonferroni')
  agr=pert(p,g0$weight)
  if(method=='TCC')stopifnot(all(h==tt$hits),max(abs(tt$bonf-adjusted))<1e-9,all((tt$perturbation<.05)==(agr<.05),na.rm=TRUE))
  cen=adjusted<.05; cp=!is.na(agr)&agr<.05
  for(lab in c("immune","immune_full")){
    flag=a[[lab]]
    z=S5(cen,flag);u=S5(cp,flag);r=S5(raw<.05,flag)
    d=data.frame(mode=mode,method=method,definition=lab,total_genes=sum(ok),annotated_calls=K,
      raw_n=r[1],raw_immune=r[2],raw_p=r[5],
      classical_n=z[1],classical_immune=z[2],classical_fraction=z[3],classical_fold=z[4],classical_p=z[5],
      perturb_n=u[1],perturb_immune=u[2],perturb_fraction=u[3],perturb_fold=u[4],perturb_p=u[5],
      both=sum(cen&cp),both_immune=sum(cen&cp&flag),classical_only=sum(cen&!cp),
      perturb_only=sum(cp&!cen),perturb_only_immune=sum(cp&!cen&flag),missing=sum(is.na(agr)))
    report[[length(report)+1]]=d
  }
  oa=original[original$method==method,];idx=match(oa$GO,a$id)
  checks[[length(checks)+1]]=data.frame(method=method,mode=mode,published_K=oa$K[1],new_K=K,
        hits_match=sum(h[idx]==oa$hits,na.rm=TRUE),reconstructed=sum(is.finite(oa$hits)),
        original_adjusted=sum(oa$adjusted_pass),new_adjusted=sum(cen&a$immune),same_set=setequal(oa$GO[oa$adjusted_pass],a$id[cen&a$immune]))
  if(nB==30L){
    file=gzfile(paste0(prefix,mode,'_',method,'.csv.gz'),open='wt')
    write.csv(data.frame(a,hits=h,raw=raw,bonf=adjusted,perturbation=agr),file,row.names=FALSE)
    close(file)
  }
 }
}
df=do.call(rbind,report)
write.csv(df,paste0(prefix,'comparison.csv'),row.names=FALSE)
write.csv(do.call(rbind,checks),paste0(prefix,'margins.csv'),row.names=FALSE)
print(df[df$definition=='immune',c('mode','method','classical_n','classical_immune','classical_p','perturb_n','perturb_immune','perturb_p')],digits=4,row.names=FALSE)
print(do.call(rbind,checks),row.names=FALSE)
