#!/usr/bin/env Rscript
out <- 'outputs/figure3_20260908'
a <- read.csv(file.path(out,'final_populations.csv'))
colors <- c(DE='#D55E00',SM='#0072B2')
# Common limits include every displayed particle and the 99% target contour.
lims <- list(x=range(c(-2.1,4.1,a$x1)),y=range(c(-.4,17,a$x2)),
             u=range(c(-3.1,3.1,a$u)),v=range(c(-3.1,3.1,a$v)))
individual_limits <- list(x=range(c(-2.1,4.1,a$x1[a$replica<=3])),
                         y=range(c(-.4,17,a$x2[a$replica<=3])))
pad <- function(x) x+c(-1,1)*diff(x)*.035
contours <- function(sigma,ridge=FALSE){
 for(p in c(.99,.95,.5)){
  rad<-sqrt(-2*log(1-p));t<-seq(0,2*pi,length.out=1600)
  u<-rad*cos(t);v<-rad*sin(t)
  x<-if(ridge)u else 1+u;y<-if(ridge)v else x*x+sigma*v
  polygon(x,y,col=adjustcolor('#999999',.055),border=adjustcolor('#444444',.65),lwd=.6,lty=if(p==.5)1 else 2)
 }
}
panel <- function(z,sigma,move,ridge=FALSE,individual=FALSE){
 par(mar=c(2.7,3.2,1.9,.5),mgp=c(1.8,.55,0),las=1)
 bounds<-if(individual)individual_limits else lims
 plot(NA,xlim=pad(if(ridge)lims$u else bounds$x),ylim=pad(if(ridge)lims$v else bounds$y),
      xlab=if(ridge)'u' else expression(x[1]),ylab=if(ridge)'v' else expression(x[2]),
      axes=FALSE,xaxs='i',yaxs='i')
 axis(1,cex.axis=.75);axis(2,cex.axis=.75);box(bty='l')
 contours(sigma,ridge)
 points(if(ridge)z$u else z$x1,if(ridge)z$v else z$x2,pch=16,
        cex=if(individual).75 else .3,col=adjustcolor(colors[move],if(individual).9 else if(ridge).25 else .5))
 title(main=paste0(move,'   |   L = ',unique(z$L),'   |   sigma2 = ',sigma,
                   if(individual)paste0('   |   replica ',unique(z$replica)) else ''),cex.main=.88)
}
pdf(file.path(out,'figure3_final_scatter.pdf'),width=8.8,height=11.7,family='Times',useDingbats=FALSE)
for(ridge in c(FALSE,TRUE)){
 par(mfrow=c(4,2),oma=c(3,0,2.4,0))
 for(L in c(10,50))for(sigma in c(.1,.03))for(move in c('DE','SM')){
  z<-a[a$L==L & a$sigma==sigma & a$move==move,]
  panel(z,sigma,move,ridge)
 }
 mtext(if(ridge)'Final populations: standardized ridge coordinates' else 'Final populations: original Rosenbrock coordinates',
       outer=TRUE,side=3,line=1,cex=1.1)
 mtext('262144 sweeps; all 256 populations pooled in each panel',outer=TRUE,side=3,line=-.1,cex=.85)
 mtext('Contours enclose 50% (solid), 95% and 99% (dashed) of the exact target. All particles shown; no jitter.',
       outer=TRUE,side=1,line=.2,cex=.76)
 mtext(if(ridge)'u = x1 - 1; v = (x2 - x1^2)/sigma2. The target is N(0,I2).' else
       '2560 particles per L = 10 panel; 12800 per L = 50 panel. Identical axes and point opacity.',
       outer=TRUE,side=1,line=1.1,cex=.76)
}
dev.off()
pdf(file.path(out,'figure3_individual_populations.pdf'),width=11,height=7.6,family='Times',useDingbats=FALSE)
for(L in c(10,50))for(sigma in c(.1,.03)){
 par(mfrow=c(2,3),oma=c(3,0,2.4,0))
 for(move in c('DE','SM'))for(rep in 1:3){
  z<-a[a$L==L & a$sigma==sigma & a$move==move & a$replica==rep,]
  panel(z,sigma,move,individual=TRUE)
 }
 mtext('Individual final populations: first three replica IDs',outer=TRUE,side=3,line=1,cex=1.1)
 mtext('262144 sweeps. Matched columns started from identical clouds; proposal randomness differs.',
       outer=TRUE,side=3,line=-.1,cex=.85)
 mtext('Every walker shown. Replica selection is independent of the observed outcome.',outer=TRUE,side=1,line=.2,cex=.85)
 mtext('Contours: exact target 50%, 95%, 99%. All panels use the same physical axes.',outer=TRUE,side=1,line=1.1,cex=.8)
}
dev.off()
