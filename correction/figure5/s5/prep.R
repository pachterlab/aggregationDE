suppressPackageStartupMessages(library(sleuth))
suppressPackageStartupMessages(library(matrixStats))
stopifnot(as.character(packageVersion('sleuth'))=='0.29.0')
if (requireNamespace('data.table',quietly=TRUE)) data.table::setDTthreads(1)
s=read.delim('../../../SRP100701/sample_table.txt')
s=transform(s,sample=Run_s,gender=factor(gender_s),treatment=factor(treatment_s),region=factor(tissue_region_s))
tx=read.delim('build/transcripts.tsv',stringsAsFactors=FALSE)
runs=read.csv('../results/runs.csv')
stopifnot(identical(s$sample,runs$run),!anyDuplicated(tx$tx),nrow(tx)==105129)
nt=nrow(tx)
readMatrix=function(file){
 data=readBin(file,what='double',n=nt)
 stopifnot(length(data)==nt,all(is.finite(data)),all(data>=0))
 data
}
eff=readMatrix('build/eff.bin')
stopifnot(all(eff>0))
x=vapply(0:23,function(i)readMatrix(paste0('build/m',i,'.bin')),numeric(nt))
stopifnot(all(abs(colSums(x)-runs$pseudoaligned)<.001))
dimnames(x)=list(tx$tx,s$sample)
passed=apply(x,1,sleuth:::basic_filter)
sf=sleuth:::norm_factors(x[passed,,drop=FALSE])
eligible=unique(tx$gene[passed])
gene=unique(tx$gene)
m=match(tx$gene,gene)
med=tapply(eff,tx$gene,median)
toGene=function(z){
 q=rowsum(z/eff*as.numeric(med[tx$gene]),m,reorder=FALSE)
 rownames(q)=gene
 q
}
normalized=sweep(x,2,sf,'/')
# Confirm the vectorized gene transformation against the historical implementation.
samples=1:2
inp=data.frame(target_id=rep(tx$tx,length(samples)),sample=rep(s$sample[samples],each=nt),est_counts=c(normalized[,samples]),eff_len=rep(eff,length(samples)))
sc=transform(inp,scale_factor=as.numeric(med[tx$gene]))
reference=sleuth:::reads_per_base_transform(inp,sc,'genes',data.frame(target_id=tx$tx,genes=tx$gene))
gn=toGene(normalized)
delta=max(abs(gn[cbind(match(reference$target_id,rownames(gn)),match(reference$sample,s$sample))]-reference$scaled_reads_per_base))
cat('obs max gene sum difference',delta,'\n');stopifnot(delta<1e-7)
y=list(tx=sleuth:::log_transform(normalized[passed,]),gene=sleuth:::log_transform(gn[eligible,]))
cat('Targets passing the original filters',nrow(y$tx),nrow(y$gene),'\n')
saveRDS(list(sf=sf,y=y,tx=tx,s=s,eff=eff),file='build/obs.rds')
args=commandArgs(TRUE)
start=if(length(args))as.integer(args[1]) else 0
stop=if(length(args)>1)as.integer(args[2]) else 29
for(i in start:stop){
 fn=sprintf('build/bs%02d.rds',i)
 if(file.exists(fn)&&Sys.getenv("S5_REFRESH")!="1")next
 files=paste0('build/m',24*(i+1)+0:23,'.bin')
 for(j in 1:600){
  if(all(file.exists(files))&&all(file.size(files)==nt*8))break
  Sys.sleep(2)
 }
 stopifnot(all(file.exists(files)))
 raw=vapply(files,readMatrix,numeric(nt))
 stopifnot(all(abs(colSums(raw)-runs$pseudoaligned)<.01))
 norm=sweep(raw,2,sf,'/')
 bs=list(tx=sleuth:::log_transform(norm[passed,]),gene=sleuth:::log_transform(toGene(norm)[eligible,]))
 for(k in names(bs))dimnames(bs[[k]])=dimnames(y[[k]])
 saveRDS(bs,fn,compress=FALSE)
 cat('Finished bootstrap',i+1,'\n')
}
