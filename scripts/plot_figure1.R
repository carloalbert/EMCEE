#!/usr/bin/env Rscript
args <- commandArgs(trailingOnly=TRUE)
out <- if(length(args)) args[1] else 'outputs/figure1_20260907'
p <- read.csv(file.path(out,'points.csv'))
curve <- read.csv(file.path(out,'analytical_curve.csv'))
csm <- unique(p$c_s[p$move=='SM'])[1]
colors <- c('10'='#D55E00','20'='#7B3294','30'='#0072B2','50'='#B8860B','100'='#009E73')
draw <- function() {
  par(mar=c(4.1,4.3,0.9,0.8),mgp=c(2.6,0.7,0),tcl=-0.25,
      family='serif',cex=1,las=1,xaxs='i',yaxs='i')
  plot(NA,xlim=c(0.04,15),ylim=c(2.65,8.0),log='x',axes=FALSE,
       xlab=expression(l==(L-d)/d),ylab=expression(tau/(d*c[s])))
  axis(1,at=c(.05,.1,.2,.5,1,2,5,10),labels=c('0.05','0.1','0.2','0.5','1','2','5','10'))
  axis(2,at=3:8);box(bty='l')
  abline(h=3:8,col='#eeeeee',lwd=.55)
  lines(curve$l,curve$G,lwd=1.7,col='#222222')
  # Exact l coordinates: no horizontal jitter and no fitted empirical shape.
  for(d in c(10,20,30,50,100)) for(move in c('DE','SM')) {
    s <- p[p$d==d & p$move==move,]
    if(!nrow(s)) next
    col <- colors[as.character(d)]
    arrows(s$l,s$y-s$y_se,s$l,s$y+s$y_se,angle=90,code=3,length=.023,col=col,lwd=.9)
    points(s$l,s$y,pch=if(move=='DE') 21 else 24,
           bg=if(move=='DE') col else 'white',col=col,cex=.86,lwd=1.1)
  }
  legend('topright',legend=c('MP / Feynman-Kac',expression(d==10),expression(d==20),expression(d==30),expression(d==50),expression(d==100)),
         col=c('#222222',colors),lty=c(1,rep(NA,5)),lwd=c(1.7,rep(NA,5)),
         pch=c(NA,rep(16,5)),pt.cex=.9,bty='n',inset=c(.02,.015),cex=.92)
  legend('right',legend=c('DE','SM'),pch=c(21,24),pt.bg=c('#555555','white'),
         col='#555555',bty='n',inset=c(.035,0),cex=.92)
  text(14,4.65,labels=bquote(c[DE]==1~~','~~c[SM]==.(format(csm,digits=3))),adj=1,cex=.86)
  if(nrow(p)<78) mtext(sprintf('PRELIMINARY: %d / 78 points completed',nrow(p)),side=3,line=0,adj=0,cex=.72,col='#777777')
}
pdf(file.path(out,'figure1.pdf'),width=6.8,height=4.5,family='Times',useDingbats=FALSE)
draw();dev.off()
