# Classical Fisher enrichment and Lancaster GO perturbation, including both
# versions of the immune filter. Only the classical x coordinate is changed.
a=read.csv("results/terms.csv")[,1:5]
a$immune=as.logical(a$immune);a$immune_full=as.logical(a$immune_full)
con=gzfile('results/annotation.tsv.gz',open='rt');b=read.delim(con,header=FALSE);close(con)
stopifnot(identical(a$id,b$V1),nrow(a)==8390,sum(a$immune)==71,sum(a$immune_full)==102)
gs=strsplit(b$V2,',',fixed=TRUE)
stopifnot(all(lengths(gs)==a$size))
ix=lapply(gs,match,table=gt$gene)
N=max(a$size)
de=!is.na(gt$q)&gt$q<.05
K=sum(de[ix[[which.max(a$size)]]],na.rm=TRUE)
cat('N',N,'K',K,'\n')
a$hits=vapply(ix,function(j)sum(de[j],na.rm=TRUE),numeric(1))
a$raw=phyper(a$hits-1,K,N-K,a$size,lower.tail=FALSE)
a$bonf=p.adjust(a$raw,method='bonferroni')
a$legacy_x=suppressWarnings(as.numeric(format.pval(a$raw,digits=2,eps=1e-30)))
a$legacy_x[is.na(a$legacy_x)]=1e-30
a$legacy_x[a$hits<round(K*a$size/N,2)]=1
# Per-term aggregation, with weights summed over the TCCs assigned to the gene.
a$perturbation_raw=vapply(ix,function(j)lancaster(gt$p[j],gt$weight[j]),numeric(1))
a$perturbation=p.adjust(a$perturbation_raw,'bonferroni')
cat('missing perturbation p-values',sum(is.na(a$perturbation)),'\n')
for(k in c('legacy_x','raw','bonf','perturbation')){
  called=!is.na(a[[k]])&a[[k]]<.05
  hits=sum(a$immune&called)
  cat(k,sum(called),'immune',hits,'full',sum(called&a$immune_full),'S5',phyper(hits-1,sum(a$immune),nrow(a)-sum(a$immune),sum(called),lower.tail=FALSE),'\n')
}
write.csv(a,paste0(prefix,'_terms.csv'),row.names=FALSE)
