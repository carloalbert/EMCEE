#!/usr/bin/env Rscript
out <- 'outputs/figure1_clock_tuning_20260907'
old <- read.csv('outputs/figure1_20260907/points.csv')
new <- read.csv(file.path(out,'points.csv'))
curve <- read.csv(file.path(out,'analytical_curve.csv'))
cols <- c('10'='#D55E00','30'='#0072B2','100'='#009E73')
pdf(file.path(out,'comparison.pdf'),width=11,height=4.4,family='Times',useDingbats=FALSE)
par(mfrow=c(1,2),mar=c(4,4,2.4,.7),mgp=c(2.5,.7,0),las=1)
for(k in 1:2) {
 p <- if(k==1) old else new
 plot(NA,xlim=c(.04,15),ylim=c(2.65,8),log='x',axes=FALSE,xlab=expression(l==(L-d)/d),ylab=expression(tau/(d*c[s])))
 axis(1,at=c(.05,.1,.2,.5,1,2,5,10));axis(2,at=3:8);box(bty='l')
 abline(h=3:8,col='#eeeeee',lwd=.5);lines(curve$l,curve$G,lwd=1.6)
 for(d in c(10,30,100))for(move in c('DE','SM')) {
  s<-p[p$d==d&p$move==move,];co<-cols[as.character(d)]
  arrows(s$l,s$y-s$y_se,s$l,s$y+s$y_se,angle=90,code=3,length=.02,col=co)
  points(s$l,s$y,pch=if(move=='DE')21 else 24,bg=if(move=='DE')co else 'white',col=co,cex=.8)
 }
 title(main=if(k==1)'Current clock: cSM = 4.53' else 'Global fit: cSM = 4.40',cex.main=1.05)
 legend('topright',legend=c('d = 10','d = 30','d = 100'),col=cols,pch=16,bty='n',cex=.85)
 legend('right',legend=c('DE','SM'),pch=c(21,24),pt.bg=c('#555555','white'),col='#555555',bty='n',cex=.85)
}
dev.off()
pdf(file.path(out,'effective_clocks.pdf'),width=6.4,height=4.2,family='Times',useDingbats=FALSE)
p<-read.csv(file.path(out,'effective_clocks.csv'))
par(mar=c(4,4.2,1.2,.8),mgp=c(2.6,.7,0),las=1)
plot(NA,xlim=c(.04,15),ylim=c(3.6,5.4),log='x',axes=FALSE,xlab=expression(l==(L-d)/d),ylab=expression(tau[SM]/(d*G(l))))
axis(1,at=c(.05,.1,.2,.5,1,2,5,10));axis(2);box(bty='l')
abline(h=c(4.530289395983128,unique(new$c_s[new$move=='SM'])),lty=c(2,1),col=c('#888888','#222222'))
for(d in c(10,30,100)) {
 s<-p[p$d==d,];co<-cols[as.character(d)]
 arrows(s$l,s$effective_clock-s$se,s$l,s$effective_clock+s$se,angle=90,code=3,length=.025,col=co)
 points(s$l,s$effective_clock,pch=24,bg='white',col=co)
}
legend('topright',legend=c('d = 10','d = 30','d = 100','Current 4.53','Global fit 4.40'),col=c(cols,'#888888','#222222'),pch=c(24,24,24,NA,NA),lty=c(NA,NA,NA,2,1),bty='n',cex=.85)
dev.off()
