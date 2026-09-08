#!/usr/bin/env Rscript
out <- 'outputs/figure3_20260908'
a <- read.csv(file.path(out,'distances.csv'))
floors <- read.csv(file.path(out,'reference_floors.csv'))
colors <- c(DE='#D55E00',SM='#0072B2')
xt <- c(0,10,100,1000,10000,100000)
panel <- function(L,sigma,native=FALSE) {
  par(mar=c(3.7,4.1,2.2,.7),mgp=c(2.5,.6,0),las=1)
  q <- a[a$L==L & a$sigma==sigma,]
  field <- if(native)'native_sw2' else 'ridge_sw2'
  f <- floors[floors$L==L & floors$metric==if(native)paste0('native_',sigma) else 'ridge',]
  lim <- if(native)c(.012,3) else c(.009,1.2)
  plot(NA,xlim=c(0,log10(1+max(a$sweep))),ylim=lim,log='y',axes=FALSE,
       xlab='Population sweeps',ylab=expression(SW[2]))
  axis(1,at=log10(1+xt),labels=c('0','10','100','1000',expression(10^4),expression(10^5)),cex.axis=.85)
  yt <- if(native)c(.02,.05,.1,.5,1,2) else c(.01,.02,.05,.1,.5,1)
  axis(2,at=yt,labels=yt,cex.axis=.85)
  abline(h=yt,col='#eeeeee');box(bty='l')
  rect(-1,f$q025,7,f$q975,col='#dddddd',border=NA)
  abline(h=f$mean,col='#777777',lty=3)
  for(move in c('DE','SM')) {
    z <- q[q$move==move,];x <- log10(1+z$sweep);y <- z[[field]]
    if(!native)polygon(c(x,rev(x)),c(pmax(lim[1],y-1.96*z$bootstrap_se),rev(y+1.96*z$bootstrap_se)),
                       border=NA,col=adjustcolor(colors[move],.15))
    lines(x,y,col=colors[move],lwd=1.7)
  }
  title(main=bquote(L==.(L)~~','~~sigma[2]==.(sigma)),cex.main=1.1)
  legend('topright',c('DE','SM'),col=colors,lwd=1.7,bty='n',cex=.9,inset=c(.02,0))
}
for(native in c(FALSE,TRUE)) {
  name <- if(native)'figure3_native.pdf' else 'figure3.pdf'
  pdf(file.path(out,name),width=9,height=7.6,family='Times',useDingbats=FALSE)
  par(mfrow=c(2,2),oma=c(3,0,2.5,0))
  for(L in c(10,50))for(sigma in c(.1,.03))panel(L,sigma,native)
  mtext(if(native)'Rosenbrock convergence: original coordinates' else 'Rosenbrock convergence: standardized ridge coordinates',
        side=3,outer=TRUE,line=1.1,cex=1.05)
  mtext(if(native)'Sliced Wasserstein distance to an independent exact-target reference' else
        expression(u==x[1]-1~~','~~v==(x[2]-x[1]^2)/sigma[2]~~';'~~'target:'~~N(0,I[2])),
        side=3,outer=TRUE,line=-.05,cex=.9)
  mtext('256 populations pooled; 5% local-width start at (1,1). Gray: 95% equilibrium-sample range.',
        side=1,outer=TRUE,line=.35,cex=.8)
  if(!native)mtext('Colored bands: +/- 1.96 bootstrap SE, resampling whole populations. Horizontal coordinate: log(1 + sweep).',
                   side=1,outer=TRUE,line=1.2,cex=.75)
  if(native)mtext('Horizontal coordinate: log(1 + sweep). Reference: 409600 independent target samples.',
                  side=1,outer=TRUE,line=1.2,cex=.75)
  dev.off()
}
pdf(file.path(out,'figure3_diagnostics.pdf'),width=12,height=6.9,family='Times',useDingbats=FALSE)
par(mfrow=c(2,4),oma=c(2.2,0,2.4,0))
for(row in 1:2)for(L in c(10,50))for(sigma in c(.1,.03)) {
  par(mar=c(3.6,3.8,2,.45),mgp=c(2.5,.65,0),las=1)
  q <- a[a$L==L & a$sigma==sigma,]
  fields <- if(row==1)c('second_u','second_v') else c('scaled_variance_mean_u','scaled_variance_mean_v')
  plot(NA,xlim=c(0,log10(1+max(a$sweep))),ylim=c(0,max(1.3,q[[fields[1]]],q[[fields[2]]])),axes=FALSE,
       xlab='Population sweeps',ylab=if(row==1)'Second moment' else 'L x variance of population mean')
  axis(1,at=log10(1+c(0,100,10000,100000)),labels=c('0',expression(10^2),expression(10^4),expression(10^5)),cex.axis=.8)
  axis(2,cex.axis=.8);box(bty='l');abline(h=1,col='#777777',lty=3)
  for(move in c('DE','SM'))for(j in 1:2){
    z<-q[q$move==move,]
    lines(log10(1+z$sweep),z[[fields[j]]],col=colors[move],lty=j,lwd=1.3)
  }
  title(main=bquote(L==.(L)~~','~~sigma[2]==.(sigma)),cex.main=1)
}
mtext('Distribution and population diagnostics',side=3,outer=TRUE,line=1.1,cex=1.1)
mtext('Orange: DE; blue: SM. Solid: u (along ridge); dashed: v (across ridge). Equilibrium value = 1.',
      side=3,outer=TRUE,line=-.1,cex=.9)
mtext('256 independent populations per case. The pooled particle marginal does not determine the joint population law.',
      side=1,outer=TRUE,line=.5,cex=.9)
dev.off()
