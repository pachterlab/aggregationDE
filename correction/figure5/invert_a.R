# Recover integer Fisher margins for each method from the high-resolution archive.
# N and term sizes follow from Ensembl 88 and the published GO releases.
ph <- function(h,K,N,n) phyper(h-1,K,N-K,n,lower.tail=FALSE)
plotp <- function(p) {
 p[is.na(p)]=1
 sm <- p < 1e-4
 p[sm] <- signif(p[sm],2)
 p[!sm] <- round(p[!sm],5)
 pmax(1e-30,p)
}
d=read.csv("results/classical_heights.csv")
annot=read.csv("results/terms.csv")
N=annot$size[annot$id=='GO:0008150'];m=nrow(annot)
stopifnot(m==8390,N==20137)
d$status=ifelse(d$height==0,"no visible bar",ifelse(d$method=="Tx" & d$group==14,"threshold overlap","visible"))
d$hits=d$K=d$raw=d$pixel_error=NA_real_
d$N=N
for (me in unique(d$method)){
  # Two smallest visible terms eliminate almost all candidate totals K.
  ii=which(d$method==me & d$status=="visible")
  cand=1:(N-1)
  for(i in ii[order(d$n[ii])]){
   n=d$n[i]
   # qhyper locates the adjacent integer hit counts that bracket a bar.
   h=qhyper(10^(-d$height[i]),cand,N-cand,n,lower.tail=FALSE)
   err=sapply(0:1,function(z) abs(335.64*(-log10(plotp(ph(h+z,cand,N,n)))-d$height[i])))
   dim(err)=c(length(cand),2)
   cand=cand[pmin(err[,1],err[,2])<=1]
   stopifnot(length(cand)>0)
  }
  stopifnot(length(cand)==1)
  cat(me,"unique K =",cand,"based on",length(ii),"unobscured bars\n")
  d$K[d$method==me]=cand
  for(i in which(d$method==me & d$height>0)){
    h=0:d$n[i];p=ph(h,cand,N,d$n[i]);score=-log10(plotp(p))
    err=abs(335.64*(score-d$height[i]))
    # Line hides the top edge of one bar, pixels 3129-3147.
    idx=which(if(d$status[i]=="visible")err<1 else abs(score+log10(.05))<.031)
    stopifnot(length(idx)==1L)
    d$hits[i]=h[idx];d$raw[i]=p[idx]
    if(d$status[i]=="visible")d$pixel_error[i]=err[idx]
  }
}
d$published_score=ifelse(is.na(d$raw),0,-log10(plotp(d$raw)))
d$bonf=ifelse(is.na(d$raw),1,pmin(1,d$raw*m))
d$unadjusted_pass=d$published_score > -log10(.05)
d$adjusted_pass=d$bonf < .05
print(aggregate(cbind(unadjusted_pass,adjusted_pass)~method,d,sum))
ref=read.csv('results/figure5a_reconstructed.csv')
stopifnot(identical(ref$GO,d$GO),identical(ref$method,d$method),all(ref$K==d$K),all.equal(ref$bonf,d$bonf))
# A second term has the same first 40 characters. The three unobscured
# bars resolve that ambiguity independently of the concealed Tx bar.
alt=annot$size[annot$id=="GO:0002824"]
for(i in which(d$group==14 & d$status=="visible")){
 e=min(abs(-log10(plotp(ph(0:alt,d$K[i],N,alt)))-d$height[i]))*335.64
 cat('Group 14 alternative',d$method[i],e,'pixels\n')
 stopifnot(e>1)
}
