# TCC pipeline for SRP100701. Use the exact archived functions for the
# size factors, trend fit, bootstrap transformation and gene-level aggregation.
source("model.R")
suppressPackageStartupMessages(library(aggregation))
stopifnot(as.character(packageVersion("aggregation"))=="1.0.1")
suppressPackageStartupMessages(library(matrixStats))
args=commandArgs(TRUE)
stopifnot(length(args)>=1,args[1] %in% c("stock","fixed"))
historical=args[1]=="stock"
mode=if(historical)"stock" else "fixed"
seed=if(length(args)>1)as.integer(args[2]) else 2018L
prefix=paste0('results/',mode,'_',seed)
con=gzfile('results/tcc_counts.tsv.gz',open='rt')
d=read.delim(con,check.names=FALSE)
close(con)
stopifnot(identical(names(d)[-(1:2)],s$sample),all(d$id==seq_len(nrow(d))))
ct=as.matrix(d[,-(1:2)]);rownames(ct)=d$id;g=d$genes;rm(d)
if(historical)ct[372527:nrow(ct),]=pmin(ct[372527:nrow(ct),],1L)
runs=read.csv("results/runs.csv")
stopifnot(all(colSums(ct)==if(historical)runs$batch_0431 else runs$pseudoaligned))
keep=rowSums(ct)>0
cat(mode,'seed',seed,'ECs',nrow(ct),'nonzero',sum(keep),'total',sum(ct),'\n')
# Only positive rows can contribute to norm_factors. It further excludes
# every row with a zero in any sample.
sf=sleuth:::norm_factors(ct[rowMins(ct)>0,,drop=FALSE])
print(sf)
y=sleuth:::log_transform(sweep(ct[keep,],2,sf,"/"))
v=numeric(nrow(y))
set.seed(seed)
for(i in seq_along(sf)){
  # Calculate the same sufficient statistics as sleuth_prep, avoiding h5 round-trips.
  x=ct[,i]
  bs=rmultinom(30,sum(x),x)
  v=v+rowVars(sleuth:::log_transform(bs[keep,,drop=FALSE]/sf[i]))/length(sf)
  rm(bs)
  cat('.')
}
cat('\n')
ord=order(rownames(y))
y=y[ord,];v=setNames(v[ord],rownames(y))
if(seed==2018L){
 ii=round(seq(1,nrow(y),length.out=3000))
 validate(y[ii,],v[ii],s)
}
cat('fitting full cohort\n')
p=rep(NA_real_,nrow(ct))
p[as.integer(rownames(y))]=sleuth_block(y,v,s)
means=rowMeans(ct);rm(y,v,ct)
cat('features with p-values',sum(!is.na(p)),'\n')
saveRDS(list(means=means,p=p,g=g,sf=sf),paste0(prefix,'_features.rds'))
single=which(g!='multi')
index=split(single,g[single])
gp=vapply(index,function(ii){
 w=log1p(means[ii])
 if(sum(w)==0)return(NA_real_)
 lancaster(p[ii],w/sum(w))
},numeric(1))
wt=vapply(index,function(ii)sum(means[ii]),numeric(1))
stopifnot(identical(names(gp),names(wt)))
gt=data.frame(gene=names(gp),p=gp,q=p.adjust(gp,'BH'),weight=wt)
write.csv(gt,paste0(prefix,'_genes.csv'),row.names=FALSE)
cat('DE genes:',sum(gt$q<.05,na.rm=TRUE),'of',nrow(gt),'\n')
source('terms.R')
