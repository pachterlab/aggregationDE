# Independent verification of panel a and the adjustments in panel b.
p=if(file.exists('data/figure5a_reconstructed.csv'))"data" else "results"
a=read.csv(file.path(p,"figure5a_reconstructed.csv"))
stopifnot(nrow(a)==68,all(table(a$method)==17),sum(a$status=="visible")==63,
          max(a$pixel_error,na.rm=TRUE)<1,sum(is.na(a$raw))==4)
ok=!is.na(a$hits)
xp=apply(a[ok,c('N','K','n','hits')],1,function(z){
 N=z[1];K=z[2];n=z[3];h=z[4]
 fisher.test(matrix(c(h,n-h,K-h,N-K-n+h),2),alternative='greater')$p.value
})
stopifnot(max(abs(xp/a$raw[ok]-1))<1e-10,all(abs(p.adjust(xp,"bonferroni",n=8390)-a$bonf[ok])<1e-10))
print(aggregate(cbind(unadjusted_pass,adjusted_pass)~method,a,sum))
for(f in list.files(p,pattern="^(fixed|stock)_[0-9]+_terms.csv$",full.names=T)){
 d=read.csv(f)
 K=d$hits[which.max(d$size)];N=max(d$size)
 x=phyper(d$hits-1,K,N-K,d$size,lower.tail=FALSE)
 stopifnot(nrow(d)==8390,sum(d$immune)==71,sum(d$immune_full)==102,
           max(abs(x-d$raw))<1e-10,max(abs(p.adjust(x,'bonferroni')-d$bonf))<1e-10,
           max(abs(p.adjust(d$perturbation_raw,'bonferroni')-d$perturbation))<1e-8)
 print(f)
 print(table(enriched=d$bonf<.05,perturbed=d$perturbation<.05))
 print(d$term[d$immune&d$bonf<.05])
}
# Test whether the published Figure S5 value can arise with the printed
# 6,396 total, given the annotation and the released name filter.
possible <- phyper(0:71-1,71,8390-71,6396,lower.tail=FALSE)
stopifnot(!any(round(possible,4)==.0896))
cat("6,396 perturbed terms with 59, 60 or 62 immune terms:",possible[c(60,61,63)],"\n")
cat("5,962 perturbed terms with 56 immune terms:",phyper(55,71,8390-71,5962,lower.tail=FALSE),"\n")
