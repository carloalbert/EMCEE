#!/usr/bin/env Rscript
out<-'outputs/bimodal_20260908'
a<-read.csv(file.path(out,'acf.csv'));fits<-read.csv(file.path(out,'exponential_fits.csv'))
colors<-c(DE='#D55E00',SM='#0072B2')
draw_acf<-function(){
 par(mar=c(4.1,4.4,2.4,.7),mgp=c(2.7,.7,0),las=1)
 plot(NA,xlim=c(0,1200),ylim=c(.001,1.08),log='y',xlab='Lag (population sweeps)',ylab=expression(R[bar(x)](t)),axes=FALSE)
 axis(1);axis(2,at=c(.001,.01,.1,1),labels=c('0.001','0.01','0.1','1'));box(bty='l')
 abline(h=c(.001,.01,.1,1),col='#eeeeee')
 for(move in c('DE','SM')){
  s<-a[a$move==move&a$observable=='x'&a$lag<=1200,];co<-colors[move]
  # Show central estimates only where resolved at >=2 standard errors.
  s$acf[s$acf<=2*s$se]<-NA
  good<-is.finite(s$acf);indices<-split(which(good),cumsum(c(TRUE,diff(which(good))>1)))
  for(idx in indices){
   if(length(idx)<2)next
   polygon(c(s$lag[idx],rev(s$lag[idx])),c(pmax(.001,s$acf[idx]-1.96*s$se[idx]),rev(s$acf[idx]+1.96*s$se[idx])),col=adjustcolor(co,.18),border=NA)
  }
  lines(s$lag,s$acf,col=co,lwd=1.7)
  f<-fits[fits$move==move,];tt<-seq(0,min(1200,f$fit_lag_max),length.out=1000)
  yy<-f$weight_fast*exp(-tt/f$tau_fast)+(1-f$weight_fast)*exp(-tt/f$tau_slow)
  lines(tt,yy,col='#238B45',lty=if(move=='DE')2 else 3,lwd=1.3)
 }
 legend('topright',legend=c('DE','SM','Two-exponential fits'),col=c(colors,'#238B45'),lty=c(1,1,2),lwd=c(1.7,1.7,1.3),bty='n',cex=.92)
 title(main='2D Gaussian mixture: 80:20 masses, separation = 8 sigma',cex.main=.97)
 mtext('L = 20; shaded bands: 95% pointwise Monte Carlo intervals',side=3,line=.25,cex=.74)
}
pdf(file.path(out,'bimodal_acf.pdf'),width=6.6,height=4.5,family='Times',useDingbats=FALSE);draw_acf();dev.off()
pdf(file.path(out,'target.pdf'),width=6.2,height=3.3,family='Times',useDingbats=FALSE)
x<-seq(-8,8,length.out=350);y<-seq(-4,4,length.out=180)
z<-outer(.8*dnorm(x+4)+.2*dnorm(x-4),dnorm(y))
par(mar=c(3.5,3.6,1,.6),mgp=c(2,.6,0));contour(x,y,z,levels=max(z)*c(.02,.08,.2,.5,.8),drawlabels=FALSE,xlab=expression(x[1]),ylab=expression(x[2]),asp=1,col='#555555')
text(c(-4,4),c(2.8,2.8),c('80%','20%'));points(c(-4,4),c(0,0),pch=3)
dev.off()
