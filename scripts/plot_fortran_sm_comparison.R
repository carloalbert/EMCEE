args <- commandArgs(trailingOnly=TRUE)
out <- if(length(args)) args[1] else "outputs/fortran_sm_comparison_20260914_v3"
x <- read.csv(file.path(out,"plot_data.csv"))
png(file.path(out,"comparison.png"),width=1800,height=1300,res=170)
par(mfrow=c(2,2),mar=c(4.3,4.5,3,1),oma=c(0,0,2.5,0))
cols <- c("#176AA0","#C5532C")
band <- function(t,y,se,col) polygon(c(t,rev(t)),c(y-1.96*se,rev(y+1.96*se)),
                                    col=adjustcolor(col,alpha.f=.17),border=NA)
draw <- function(cumulative=FALSE) {
  f <- if(cumulative) x$f_iat else x$fortran_acf
  j <- if(cumulative) x$j_iat else x$julia_acf
  fs <- if(cumulative) x$f_iat_se else x$fortran_se
  js <- if(cumulative) x$j_iat_se else x$julia_se
  plot(x$lag,f,type="n",log="x",ylim=range(f-2*fs,f+2*fs,j-2*js,j+2*js),
       xlab="Lag / cutoff (population sweeps)",
       ylab=if(cumulative) "Two-sided truncated IAT" else "Population-mean ACF",
       main=if(cumulative) "Cumulative integral: tail remains unresolved" else "Matched population-mean ACFs")
  abline(h=0,col="gray75")
  band(x$lag,f,fs,cols[1]);band(x$lag,j,js,cols[2])
  lines(x$lag,f,col=cols[1],lwd=1.5);lines(x$lag,j,col=cols[2],lwd=1.5)
  legend("topright",c("Fortran","Julia"),col=cols,lty=1,bty="n")
}
draw()
plot(x$lag,x$difference/x$difference_se,type="l",log="x",ylim=c(-4,4),col="#413F46",
     xlab="Lag (population sweeps)",ylab="Difference / combined SE",main="Fortran minus Julia")
abline(h=0,col="gray60");abline(h=c(-1.96,1.96),lty=2,col="gray50")
draw(TRUE)
y <- x[x$lag<=5000,]
plot(y$lag,y$fortran_acf,type="n",ylim=c(-.015,.12),xlim=c(500,5000),
     xlab="Lag (population sweeps)",ylab="Population-mean ACF",main="Late ACF with pointwise 95% bands")
abline(h=0,col="gray60")
band(y$lag,y$fortran_acf,y$fortran_se,cols[1]);band(y$lag,y$julia_acf,y$julia_se,cols[2])
lines(y$lag,y$fortran_acf,col=cols[1]);lines(y$lag,y$julia_acf,col=cols[2])
mtext("SM: d=10, L=11, a=1+2.151/sqrt(10) | 128 replicas x 262,144 sweeps per code",outer=TRUE,cex=1)
dev.off()
