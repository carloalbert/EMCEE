#!/usr/bin/env Rscript
out <- 'outputs/bimodal_20260908'
a <- read.csv(file.path(out,'acf.csv'))
fits <- read.csv(file.path(out,'exponential_fits.csv'))
de_fit <- subset(read.csv(file.path(out,'DE_early_fit_range_check.csv')),components==3 & max_lag==363)
colors <- c(DE='#D55E00',SM='#0072B2')
pdf(file.path(out,'bimodal_acf_short.pdf'),width=10,height=4.6,family='Times',useDingbats=FALSE)
par(mfrow=c(1,2),oma=c(2.1,0,2.1,0),mar=c(3.7,4.2,2.1,.7),mgp=c(2.6,.65,0),las=1)
for(early in c(TRUE,FALSE)){
 xmax<-if(early)20 else 200;yl<-if(early)c(.15,1.04) else c(.003,1.04)
 plot(NA,xlim=c(0,xmax),ylim=yl,log='y',axes=FALSE,
      xlab='Lag (population sweeps)',ylab=expression(R[bar(x)[1]](t)))
 axis(1);yt<-if(early)c(.15,.2,.3,.5,.7,1) else c(.003,.01,.03,.1,.3,1)
 axis(2,at=yt,labels=yt);abline(h=yt,col='#eeeeee');box(bty='l')
 for(move in c('DE','SM')){
  z<-a[a$move==move & a$observable=='x' & a$lag<=xmax,];co<-colors[move]
  polygon(c(z$lag,rev(z$lag)),c(pmax(yl[1],z$acf-1.96*z$se),rev(z$acf+1.96*z$se)),border=NA,col=adjustcolor(co,.18))
  lines(z$lag,z$acf,col=co,lwd=1.8)
  if(early)points(z$lag,z$acf,pch=16,cex=.3,col=co)
 }
 if(early){
  tt<-seq(0,xmax,length.out=600)
  lag0<-a$acf[a$move=='DE' & a$observable=='x' & a$lag==0]
  parts<-sweep(exp(-outer(tt,1/de_fit$timescale)),2,de_fit$weight*lag0,'*')
  lines(tt,rowSums(parts),col='#333333',lwd=1.25,lty=2)
  lines(tt,rowSums(parts[,-1]),col='#777777',lwd=1.2,lty=3)
  legend('bottomleft',c('DE ACF','SM ACF','DE: three-exponential fit','DE fit without fastest term'),
         col=c(colors,'#333333','#777777'),lty=c(1,1,2,3),lwd=c(1.8,1.8,1.25,1.2),bty='n',cex=.78)
  mtext('Fastest fitted DE component: 3.65 sweeps, weight 0.296',side=3,line=.2,cex=.67)
 }else legend('topright',c('DE','SM'),col=colors,lty=1,lwd=1.8,bty='n',cex=.9)
 title(main=if(early)'DE and SM: first 20 sweeps' else 'DE and SM: first 200 sweeps',cex.main=1,line=1.2)
}
mtext('Bimodal target: 80:20 masses, separation = 8; L = 20',side=3,outer=TRUE,line=.7,cex=1.05)
mtext('Linear lag axes; logarithmic ACF axes. Shading: 95% pointwise Monte Carlo bands.',side=1,outer=TRUE,line=.2,cex=.82)
mtext('Same stationary simulations: 128 replicas per move, 262144 sweeps per replica.',side=1,outer=TRUE,line=1.1,cex=.8)
dev.off()
