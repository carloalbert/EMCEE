#!/usr/bin/env Rscript
# Descriptive fit-range check, not an independent-lag chi-square test.
out<-'outputs/bimodal_20260908'
a<-read.csv(file.path(out,'acf.csv'))
a<-subset(a,move=='DE' & observable=='x' & lag<=363 & acf>3*se)
norm<-a$acf[1];a$acf<-a$acf/norm;a$se<-a$se/norm
rows<-list()
for(mx in c(60,150,363))for(n in 2:3){
 q<-subset(a,lag<=mx);w<-1/pmax(q$se,.02*q$acf)^2
 unpack<-function(p){tt<-cumsum(exp(p[1:n]));ww<-exp(c(p[(n+1):(2*n-1)],0));list(t=tt,w=ww/sum(ww))}
 objective<-function(p){v<-unpack(p);pred<-drop(exp(-outer(q$lag,1/v$t))%*%v$w);sum(w*(pred-q$acf)^2)}
 tt<-if(n==3)c(2,12,90) else c(10,80);ww<-if(n==3)c(.2,.7,.1) else c(.9,.1)
 p<-c(log(diff(c(0,tt))),log(ww[1:(n-1)]/ww[n]))
 fit<-optim(p,objective,method='Nelder-Mead',control=list(maxit=20000,reltol=1e-12))
 stopifnot(fit$convergence==0)
 v<-unpack(fit$par)
 for(j in 1:n)rows[[length(rows)+1]]<-data.frame(components=n,max_lag=mx,component=j,timescale=v$t[j],weight=v$w[j],objective=fit$value)
}
write.csv(do.call(rbind,rows),file.path(out,'DE_early_fit_range_check.csv'),row.names=FALSE)
