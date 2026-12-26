suppressPackageStartupMessages(library(sleuth))
stopifnot(as.character(packageVersion('sleuth'))=='0.29.0')
options(stringsAsFactors=FALSE)
s=read.delim("../../SRP100701/sample_table.txt")
s=transform(s,sample=Run_s,gender=factor(gender_s),treatment=factor(treatment_s),region=factor(tissue_region_s))
forms=list(full=~gender+treatment+region,reduced=~gender+region)
# The same per-feature OLS as sleuth 0.29.0, applied to blocks of columns
# to avoid materializing several hundred thousand individual lm objects.
sleuth_block=function(y,v,s) {
  fit=function(form) {
    X=model.matrix(form,s)
    stopifnot(nrow(X)==ncol(y),identical(colnames(y),s$sample))
    rss=numeric(nrow(y))
    for(start in seq(1,nrow(y),by=4000)){
     rows=start:min(nrow(y),start+3999)
     e=lm.fit(X,t(y[rows,,drop=FALSE]))$residuals
     rss[rows]=if(length(rows)==1)sum(e^2) else colSums(e^2)
    }
    tab=data.frame(target_id=rownames(y),rss=rss,mean_obs=apply(y,1,mean),sigma_q_sq=as.numeric(v),
                   sigma_sq=rss/(nrow(X)-ncol(X))-v,stringsAsFactors=FALSE)
    tab$sigma_sq_pmax=pmax(tab$sigma_sq,0)
    sw=sleuth:::sliding_window_grouping(tab,"mean_obs","sigma_sq_pmax",ignore_zeroes=TRUE)
    sh=sleuth:::shrink_df(sw,sqrt(sqrt(sigma_sq_pmax))~mean_obs,"iqr")
    sh=sh[match(rownames(y),sh$target_id),]
    variance=pmax(sh$shrink^4,sh$sigma_sq)+sh$sigma_q_sq
    -0.5*(nrow(X)*log(2*pi*variance)+rss/variance)
  }
  ll=lapply(forms,fit)
  pchisq(2*(ll$full-ll$reduced),df=1,lower.tail=FALSE)
}
validate=function(y,v,s){
  # Direct call to the original sleuth model and LRT on a deterministic subset.
  obj=structure(list(sample_to_covariates=s,bs_summary=list(obs_counts=y,sigma_q_sq=v),
              gene_mode=FALSE),class='sleuth')
  obj=sleuth_fit(obj,forms$full,"full")
  obj=sleuth_fit(obj,forms$reduced,"reduced")
  obj=sleuth_lrt(obj,"reduced","full")
  direct=obj$tests$lrt[['reduced:full']]
  stopifnot(!is.null(direct),nrow(direct)==nrow(y))
  p=direct$pval[match(rownames(y),direct$target_id)]
  fast=sleuth_block(y,v,s)
  stopifnot(identical(is.na(as.numeric(p)),is.na(as.numeric(fast))),sum(is.finite(p))>0.95*length(p))
  err=max(abs(p-fast),na.rm=TRUE)
  cat('Checked',length(p),'LRT p-values against sleuth, maximum absolute difference',err,'\n')
  stopifnot(err<1e-6)
}
