#!/usr/bin/env Rscript
args<-commandArgs(trailingOnly=TRUE)
base<-if(length(args)) args[1] else 'outputs'
out<-file.path(base,'figure2_20260909');dir.create(out,showWarnings=FALSE,recursive=TRUE)
b<-read.csv(file.path(base,'bimodal_20260908/acf.csv'))
r<-subset(read.csv(file.path(base,'rosenbrock_20260908/acf.csv')),sigma==.1 & observable=='x' & lag>=1)
pdf(file.path(out,'figure2.pdf'),width=10,height=4.05,family='Times',useDingbats=FALSE)
par(mfrow=c(1,2),mar=c(3.8,4.2,.5,.6),mgp=c(2.6,.65,0),las=1)
plot(NA,xlim=c(0,200),ylim=c(.003,1.04),log='y',axes=FALSE,
     xlab='Lag (population sweeps)',ylab=expression(R[bar(x)[1]](t)))
axis(1);yt<-c(.003,.01,.03,.1,.3,1);axis(2,at=yt,labels=yt);abline(h=yt,col='#eeeeee');box(bty='l')
colors<-c(DE='#0072B2',SM='#D55E00')
for(move in c('DE','SM')){
 z<-b[b$move==move & b$observable=='x' & b$lag<=200,];co<-colors[move]
 polygon(c(z$lag,rev(z$lag)),c(pmax(.003,z$acf-1.96*z$se),rev(z$acf+1.96*z$se)),border=NA,col=adjustcolor(co,.18))
 lines(z$lag,z$acf,col=co,lwd=1.8)
}
legend('topright',c('DE','SM'),col=colors,lty=1,lwd=1.8,bty='n',cex=.9)
plot(NA,xlim=c(1,max(r$lag)),ylim=c(.0005,1.08),log='xy',axes=FALSE,
     xlab='Lag (population sweeps)',ylab=expression(R[bar(x)[1]](t)))
axis(1,at=10^(0:4),labels=c('1','10','100','1000',expression(10^4)),cex.axis=.9)
axis(2,at=10^(-3:0),labels=c('0.001','0.01','0.1','1'));box(bty='l')
abline(h=10^(-3:0),col='#eeeeee');abline(v=10^(1:4),col='#f5f5f5')
colors<-c(DE50='#0072B2',SM50='#D55E00',DE10='#0072B2',SM10='#D55E00')
for(L in c(50,10))for(move in c('DE','SM')){
 z<-r[r$L==L & r$move==move,];co<-colors[paste0(move,L)];ok<-z$acf>2*z$se
 for(i in seq_len(nrow(z)-5))if(all(!ok[i:(i+5)])){ok[i:nrow(z)]<-FALSE;break}
 ii<-which(ok);if(length(ii)<2)next
 blocks<-split(ii,cumsum(c(TRUE,diff(ii)>1)))
 for(idx in blocks){
  if(length(idx)<2)next
  polygon(c(z$lag[idx],rev(z$lag[idx])),c(pmax(.0005,z$acf[idx]-1.96*z$se[idx]),rev(z$acf[idx]+1.96*z$se[idx])),col=adjustcolor(co,.13),border=NA)
 }
 yy<-z$acf;yy[!ok]<-NA;lines(z$lag,yy,col=co,lwd=1.7,lty=if(L==50)1 else 2)
}
legend('bottomleft',c('DE, L = 50','SM, L = 50','DE, L = 10','SM, L = 10'),col=colors,lty=c(1,1,2,2),lwd=1.7,bty='n',cex=.83)
dev.off()
