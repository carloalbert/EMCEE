#!/usr/bin/env Rscript
out <- 'outputs/bimodal_20260908'
a <- read.csv(file.path(out,'acf.csv'))
fits <- read.csv(file.path(out,'exponential_fits.csv'))
colors <- c(DE='#D55E00',SM='#0072B2')
pdf(file.path(out,'bimodal_acf_short.pdf'),width=10,height=4.6,family='Times',useDingbats=FALSE)
par(mfrow=c(1,2),oma=c(2.1,0,2.1,0),mar=c(3.7,4.2,2.1,.7),mgp=c(2.6,.65,0),las=1)
for(early in c(TRUE,FALSE)){
 xmax<-if(early)60 else 200;yl<-if(early)c(.64,1.015) else c(.003,1.04)
 plot(NA,xlim=c(0,xmax),ylim=yl,log='y',axes=FALSE,
      xlab='Lag (population sweeps)',ylab=expression(R[bar(x)[1]](t)))
 axis(1);yt<-if(early)c(.65,.7,.8,.9,1) else c(.003,.01,.03,.1,.3,1)
 axis(2,at=yt,labels=yt);abline(h=yt,col='#eeeeee');box(bty='l')
 for(move in if(early)'SM' else c('DE','SM')){
  z<-a[a$move==move & a$observable=='x' & a$lag<=xmax,];co<-colors[move]
  polygon(c(z$lag,rev(z$lag)),c(pmax(yl[1],z$acf-1.96*z$se),rev(z$acf+1.96*z$se)),border=NA,col=adjustcolor(co,.18))
  lines(z$lag,z$acf,col=co,lwd=1.8)
  if(early)points(z$lag,z$acf,pch=16,cex=.3,col=co)
 }
 if(early){
  f<-fits[fits$move=='SM',];tt<-seq(0,xmax,length.out=600)
  lines(tt,(1-f$weight_fast)*exp(-tt/f$tau_slow),col='#555555',lwd=1.3,lty=2)
  legend('topright',c('SM ACF','Slow component (descriptive fit)'),col=c(colors['SM'],'#555555'),lty=c(1,2),lwd=c(1.8,1.3),bty='n',cex=.82)
 }else legend('topright',c('DE','SM'),col=colors,lty=1,lwd=1.8,bty='n',cex=.9)
 title(main=if(early)'SM: initial slope and crossover' else 'DE and SM: first 200 sweeps',cex.main=1)
}
mtext('Bimodal target: 80:20 masses, separation = 8; L = 20',side=3,outer=TRUE,line=.7,cex=1.05)
mtext('Linear lag axes; logarithmic ACF axes. Shading: 95% pointwise Monte Carlo bands.',side=1,outer=TRUE,line=.2,cex=.82)
mtext('Same stationary simulations: 128 replicas per move, 262144 sweeps per replica.',side=1,outer=TRUE,line=1.1,cex=.8)
dev.off()
