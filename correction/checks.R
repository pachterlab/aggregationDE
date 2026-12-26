# Helpers for the rerun. Run Rscript --vanilla checks.R for the small regression tests.
# For each of the four classical analyses, use classical_scores(resultTopGO.classic)
# after runTest and join to complete GO term names by GO.ID, before subsetting.
adjust_classical <- function(p) {
    stopifnot(is.numeric(p), !anyNA(p), length(p)>0L, !is.null(names(p)),
              !anyDuplicated(names(p)), all(is.finite(p) & p>=0 & p<=1))
    data.frame(GO.ID=names(p), raw=unname(p), fwer=unname(p.adjust(p,'bonferroni')),
               stringsAsFactors=FALSE)
}
classical_scores <- function(resultTopGO.classic)
    adjust_classical(topGO::score(resultTopGO.classic))

# Inputs are raw p-values with one row per gene in the simulation truth universe.
# Keep genes with missing p-values in the sensitivity denominator.
prepare_trial <- function(x,methods) {
    stopifnot(all(c('genes','de',methods) %in% names(x)), !anyNA(x$genes),
              !anyDuplicated(x$genes), !anyNA(x$de), all(x$de %in% 0:1))
    x <- as.data.frame(x)[c('genes','de',methods)]
    for (m in methods) {
        v <- x[[m]]
        stopifnot(is.numeric(v), all(is.na(v) | (is.finite(v) & v>=0 & v<=1)))
        x[[m]] <- p.adjust(v,method='BH',n=sum(!is.na(v)))
    }
    x
}
# Each method is evaluated at the same call count across trials. For tied
# adjusted values, rank by raw p then gene ID. Keep only shared ranks.
rank_curve <- function(trials,method) {
    stopifnot(length(trials)>0)
    a <- lapply(trials,function(x) {
        z <- prepare_trial(x,method)
        k <- order(z[[method]],x[[method]],as.character(z$genes),na.last=NA)
        stopifnot(length(k)>0,sum(z$de)>0)
        data.frame(calls=seq_along(k),fdr=cumsum(!z$de[k])/seq_along(k),
                   sensitivity=cumsum(z$de[k])/sum(z$de),q=z[[method]][k])
    })
    n <- min(vapply(a,nrow,integer(1)))
    data.frame(Reduce('+',lapply(a,function(v) as.matrix(v[seq_len(n),,drop=FALSE])))/length(a))
}
if (sys.nframe()==0) {
    test <- setNames(c(.0001,.001,.03,rep(1,8387)),paste0('term',1:8390))
    y <- adjust_classical(test)
    stopifnot(abs(y$fwer[1]-.839)<1e-12,all(y$fwer[-1]==1))
    x <- data.frame(genes=letters[1:4],de=c(TRUE,FALSE,TRUE,TRUE),
                    method=c(.01,.02,.6,NA_real_))
    z <- prepare_trial(x,'method')
    stopifnot(isTRUE(all.equal(z$method,c(.03,.03,.6,NA_real_))))
    u <- rank_curve(list(x,x[4:1,]),'method')
    stopifnot(isTRUE(all.equal(u$fdr,c(0,1/2,1/3))),
              isTRUE(all.equal(u$sensitivity,c(1/3,1/3,2/3))))
    print(head(y,3))
    print(u)
}
