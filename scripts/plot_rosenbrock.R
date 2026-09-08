#!/usr/bin/env Rscript
out<-'outputs/rosenbrock_20260908';a<-read.csv(file.path(out,'acf.csv'))
colors<-c(DE50='#D55E00',SM50='#0072B2',DE10='#009E73',SM10='#CC3366')
panel<-function(sigma,obs='x',heading=TRUE){
 par(mar=c(4.1,4.25,2.5,.65),mgp=c(2.6,.7,0),las=1)
 plot(NA,xlim=c(1,max(a$lag)),ylim=c(.0005,1.08),log='xy',axes=FALSE,
      xlab='Lag (population sweeps)',ylab=if(obs=='x') expression(R[bar(x)[1]](t)) else expression(R[bar(x)[2]](t)))
 axis(1,at=10^(0:5),labels=c('1','10','100','1000','10000','100000'),cex.axis=.85)
 axis(2,at=10^(-3:0),labels=c('0.001','0.01','0.1','1'));box(bty='l')
 abline(h=10^(-3:0),col='#eeeeee');abline(v=10^(1:4),col='#f5f5f5')
 for(L in c(50,10))for(move in c('DE','SM')){
  q<-a[a$sigma==sigma&a$L==L&a$move==move&a$observable==obs&a$lag>=1,]
  co<-colors[paste0(move,L)];ok<-q$acf>2*q$se
  # Stop at sustained loss of resolution, rather than drawing isolated later noise peaks.
  for(i in seq_len(nrow(q)-5))if(all(!ok[i:(i+5)])){ok[i:nrow(q)]<-FALSE;break}
  ii<-which(ok);if(length(ii)<2)next
  blocks<-split(ii,cumsum(c(TRUE,diff(ii)>1)))
  for(idx in blocks){
   if(length(idx)<2)next
   polygon(c(q$lag[idx],rev(q$lag[idx])),c(pmax(.0005,q$acf[idx]-1.96*q$se[idx]),rev(q$acf[idx]+1.96*q$se[idx])),col=adjustcolor(co,.13),border=NA)
  }
  yy<-q$acf;yy[!ok]<-NA
  lines(q$lag,yy,col=co,lwd=1.7,lty=if(L==50)1 else 2)
 }
 title(main=bquote(sigma[2]==.(sigma)),cex.main=1.1)
 mtext(if(sigma==.1)'64 replicas x 262144 sweeps' else '128 replicas x 1048576 sweeps',side=3,line=.2,cex=.7)
 legend('bottomleft',legend=c('DE, L = 50','SM, L = 50','DE, L = 10','SM, L = 10'),col=colors,lty=c(1,1,2,2),lwd=1.7,bty='n',cex=.83)
}
pdf(file.path(out,'rosenbrock_acf.pdf'),width=10.2,height=4.5,family='Times',useDingbats=FALSE)
par(mfrow=c(1,2),oma=c(.2,0,1.2,0));panel(.1);panel(.03)
mtext('2D Rosenbrock: population-mean ACFs; 95% pointwise Monte Carlo bands',outer=TRUE,side=3,line=0,cex=.95)
dev.off()
pdf(file.path(out,'rosenbrock_y_acf.pdf'),width=10.2,height=4.5,family='Times',useDingbats=FALSE)
par(mfrow=c(1,2),oma=c(.2,0,1.2,0));panel(.1,'y');panel(.03,'y')
mtext('Second coordinate: population-mean ACFs; 95% pointwise Monte Carlo bands',outer=TRUE,side=3,line=0,cex=.95)
dev.off()
pdf(file.path(out,'rosenbrock_target.pdf'),width=10.2,height=4.7,family='Times',useDingbats=FALSE)
par(mfrow=c(1,2),mar=c(3.7,3.8,2.2,.7),mgp=c(2.4,.7,0),oma=c(0,0,1.4,0))
for(sigma in c(.1,.03)){
 plot(NA,xlim=c(-2.4,4.4),ylim=c(-.4,19),xlab=expression(x[1]),ylab=expression(x[2]),axes=FALSE)
 axis(1);axis(2);box(bty='l')
 # Exact density contours parameterized analytically to resolve very thin ridges.
 for(c in c(9,4,1)){
  xx<-seq(1-sqrt(c),1+sqrt(c),length.out=1500)
  rr<-sigma*sqrt(pmax(0,c-(xx-1)^2))
  polygon(c(xx,rev(xx)),c(xx^2+rr,rev(xx^2-rr)),border='#0072B2',col=adjustcolor('#0072B2',.13),lwd=.8)
 }
 points(1,1,pch=16,cex=.6);title(main=bquote(sigma[2]==.(sigma)),cex.main=1.1)
}
mtext(expression(x[1]%~%N(1,1)~~';'~~x[2]==x[1]^2+sigma[2]*Z~~','~~Z%~%N(0,1)),outer=TRUE,side=3,line=0,cex=1)
dev.off()
