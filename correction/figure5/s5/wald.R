suppressPackageStartupMessages(library(sleuth))
suppressPackageStartupMessages(library(aggregation))
suppressPackageStartupMessages(library(matrixStats))
stopifnot(as.character(packageVersion("sleuth"))=="0.29.0",as.character(packageVersion("aggregation"))=="1.0.1")
if(requireNamespace('data.table',quietly=TRUE)) data.table::setDTthreads(1)
silent=FALSE
args=commandArgs(TRUE)
nB=if(length(args))as.integer(args[1]) else 30L
prefix=if(nB==30L)"results/" else paste0("build/n",nB,"_",if(length(args)>1)paste0(args[2],"_")else "")
offset=if(length(args)>1)as.integer(args[2])else 0L
stopifnot(nB>1,offset>=0,nB+offset<=30)
oo=readRDS('build/obs.rds')
s=oo$s;y=oo$y;tx=oo$tx
bs=lapply(seq_len(nB),function(i)readRDS(sprintf('build/bs%02d.rds',i-1+offset)))
wald=function(kind){
  # Same estimates, transformation, uncertainty and sample order used in sleuth_prep.
  Y=y[[kind]];stopifnot(identical(colnames(Y),s$sample))
  vv=matrix(NA_real_,nrow(Y),ncol(Y))
  for(j in 1:ncol(Y)){
    x=vapply(bs,function(z)z[[kind]][,j],numeric(nrow(Y)))
    vv[,j]=rowVars(x)
  }
  sigma=setNames(rowMeans(vv),rownames(Y))
  ord=order(rownames(Y));sigma=sigma[ord];Y=Y[ord,]
  spec=structure(list(sample_to_covariates=s,bs_summary=list(obs_counts=Y,sigma_q_sq=sigma),gene_mode=(kind=='gene')),class='sleuth')
  spec=sleuth_fit(spec,~gender+treatment+region,'full')
  spec=sleuth_wt(spec,'treatmentVehicle','full')
  df=as.data.frame(sleuth_results(spec,'treatmentVehicle',which_model='full',show_all=FALSE))
  stopifnot(nrow(df)==nrow(Y),!anyDuplicated(df$target_id))
  cat(kind,'tested',nrow(df),'q<.05',sum(df$qval<.05,na.rm=TRUE),'\n')
  df
}
gene=wald('gene')
tr=wald('tx')
saveRDS(list(gene=gene,tr=tr),paste0(prefix,'wald.rds'))
gmap=tx$gene[match(tr$target_id,tx$tx)]
stopifnot(!anyNA(gmap))
idx=split(seq_len(nrow(tr)),gmap)
lp=vapply(idx,function(j)lancaster(tr$pval[j],tr$mean_obs[j]),numeric(1))
sp=vapply(idx,function(j)sidak(tr$pval[j]),numeric(1))
if(!is.null(warnings()))print(table(names(warnings())))
G=unique(tx$gene)
strip=function(g)sub('\\..*$','',g)
out=data.frame(gene=strip(G),Gene=gene$pval[match(G,gene$target_id)],Tx=unname(lp[G]),Sidak=unname(sp[G]))
stopifnot(nrow(out)==33846L,!anyDuplicated(out$gene))
for(k in c("Gene","Tx","Sidak")){
  out[[paste0(k,'_q')]]=p.adjust(out[[k]],'BH')
  cat(k,sum(out[[paste0(k,'_q')]]<.05,na.rm=TRUE),'of',sum(!is.na(out[[k]])),'\n')
}
stopifnot(isTRUE(all.equal(out$Gene_q[match(strip(gene$target_id),out$gene)],gene$qval,check.attributes=FALSE)))
out=out[order(out$gene),]
write.csv(out,paste0(prefix,"genes.csv"),row.names=FALSE)
saveRDS(out,paste0(prefix,"genes.rds"))
