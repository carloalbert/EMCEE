options(stringsAsFactors=FALSE)
d <- read.csv("outputs/fig2_digitized.csv")
c <- read.csv("outputs/universal_curve.csv")
s <- read.csv("outputs/fig2_fit_summary.csv")
small <- read.csv("outputs/fig2_small_delta_fit.csv")

cols <- c(DE="#2f806a", SM="#c65a3a")
pchmap <- c(circle=16, square=15, triangle=17, diamond=18)

svg("outputs/fig2_digitized_theta_fit.svg", width=7.2, height=4.8, pointsize=10)
par(mar=c(4.2,4.5,1.0,1.0), las=1)
plot(NA, xlim=c(.01,50), ylim=c(1.65,2.68), log="x", xlab=expression(delta[draft]==L/d-1),
     ylab=expression(paste("rescaled ",tau)), axes=FALSE)
axis(1, at=c(.01,.03,.1,.3,1,3,10,50), labels=c(".01",".03",".1",".3","1","3","10","50"))
axis(2); box(); grid(col="#dddddd", lty=1)
for (mv in c("SM","DE")) {
  z <- d[d$move==mv,]
  for (i in seq_len(nrow(z))) points(z$delta_draft[i], z$rescaled_tau[i], pch=pchmap[z$marker[i]], col=cols[mv], cex=.8)
  fac <- s$scale[s$move==mv & s$model=="factor"]
  lines(c$delta_draft, fac*c$Theta, col=cols[mv], lwd=2)
}
legend("topright", legend=c("SM points","DE points","SM: A Theta","DE: A Theta"),
       col=c(cols["SM"],cols["DE"],cols["SM"],cols["DE"]), pch=c(16,16,NA,NA), lty=c(NA,NA,1,1), lwd=c(NA,NA,2,2), bty="n")
dev.off()

# Diagnostic affine fit: rescaled_tau = intercept_s + scale_s * Theta.
draw_affine <- function(device="svg") {
  if (device == "svg") svg("outputs/fig2_digitized_theta_affine_fit.svg", width=7.2, height=4.8, pointsize=10)
  else png("outputs/fig2_digitized_theta_affine_fit.png", width=2100, height=1400, res=300)
  par(mar=c(4.2,4.5,1.0,1.0), las=1)
  plot(NA, xlim=c(.01,50), ylim=c(1.65,2.68), log="x",
       xlab=expression(delta[draft]==L/d-1), ylab=expression(paste("rescaled ",tau)), axes=FALSE)
  axis(1, at=c(.01,.03,.1,.3,1,3,10,50), labels=c(".01",".03",".1",".3","1","3","10","50")); axis(2); box(); grid(col="#dddddd")
  for (mv in c("SM","DE")) {
    z <- d[d$move==mv,]
    for (i in seq_len(nrow(z))) points(z$delta_draft[i], z$rescaled_tau[i], pch=pchmap[z$marker[i]], col=cols[mv], cex=.8)
    row <- s[s$move==mv & s$model=="affine",]
    lines(c$delta_draft, row$intercept + row$scale*c$Theta, col=cols[mv], lwd=2.2)
  }
  legend("topright", legend=c("SM points","DE points","SM: b + A Theta","DE: b + A Theta"),
         col=c(cols["SM"],cols["DE"],cols["SM"],cols["DE"]), pch=c(16,16,NA,NA),
         lty=c(NA,NA,1,1), lwd=c(NA,NA,2,2), bty="n")
  dev.off()
}
draw_affine("svg")
draw_affine("png")

png("outputs/fig2_digitized_theta_affine_fit_loglog.png", width=2100, height=1400, res=300)
par(mar=c(4.2,4.5,1.0,1.0), las=1)
plot(NA, xlim=c(.03,50), ylim=c(1.65,2.68), log="xy",
     xlab=expression(delta[draft]==L/d-1), ylab=expression(paste("rescaled ",tau)), axes=FALSE)
axis(1, at=c(.03,.05,.1,.2,.5,1,2,5,10,20,50),
     labels=c(".03",".05",".1",".2",".5","1","2","5","10","20","50"))
axis(2, at=c(1.65,1.7,1.8,1.9,2,2.2,2.4,2.6),
     labels=c("1.65","1.7","1.8","1.9","2.0","2.2","2.4","2.6"))
box(); grid(col="#dddddd")
for (mv in c("SM","DE")) {
  z <- d[d$move==mv,]
  for (i in seq_len(nrow(z))) points(z$delta_draft[i], z$rescaled_tau[i], pch=pchmap[z$marker[i]], col=cols[mv], cex=.8)
  row <- s[s$move==mv & s$model=="affine",]
  lines(c$delta_draft, row$intercept + row$scale*c$Theta, col=cols[mv], lwd=2.2)
}
legend("topright", legend=c("SM points","DE points","SM: b + A Theta","DE: b + A Theta"),
       col=c(cols["SM"],cols["DE"],cols["SM"],cols["DE"]), pch=c(16,16,NA,NA),
       lty=c(NA,NA,1,1), lwd=c(NA,NA,2,2), bty="n")
dev.off()

png("outputs/fig2_digitized_theta_fit.png", width=2100, height=1400, res=300)
par(mar=c(4.2,4.5,1.0,1.0), las=1)
plot(NA, xlim=c(.01,50), ylim=c(1.65,2.68), log="x", xlab=expression(delta[draft]==L/d-1),
     ylab=expression(paste("rescaled ",tau)), axes=FALSE)
axis(1, at=c(.01,.03,.1,.3,1,3,10,50), labels=c(".01",".03",".1",".3","1","3","10","50")); axis(2); box(); grid(col="#dddddd")
for (mv in c("SM","DE")) {
  z <- d[d$move==mv,]
  for (i in seq_len(nrow(z))) points(z$delta_draft[i], z$rescaled_tau[i], pch=pchmap[z$marker[i]], col=cols[mv], cex=.8)
  fac <- s$scale[s$move==mv & s$model=="factor"]; lines(c$delta_draft, fac*c$Theta, col=cols[mv], lwd=2)
}
legend("topright", legend=c("SM points","DE points","SM: A Theta","DE: A Theta"), col=c(cols["SM"],cols["DE"],cols["SM"],cols["DE"]), pch=c(16,16,NA,NA), lty=c(NA,NA,1,1), lwd=c(NA,NA,2,2), bty="n")
dev.off()

svg("outputs/fig2_shape_diagnostics.svg", width=7, height=6.2, pointsize=10)
par(mfrow=c(2,1), mar=c(2.0,4.5,.8,1), oma=c(3.4,0,0,0), las=1)
plot(NA, xlim=c(.03,50), ylim=range(d$rescaled_tau/d$Theta), log="x", xlab="", ylab=expression(data/Theta), axes=FALSE)
axis(2); box(); grid(col="#dddddd")
for (mv in c("SM","DE")) { z=d[d$move==mv,]; points(z$delta_draft,z$rescaled_tau/z$Theta,pch=16,col=cols[mv],cex=.7) }
legend("topleft",legend=c("SM","DE"),col=cols[c("SM","DE")],pch=16,bty="n",horiz=TRUE)
plot(NA, xlim=c(.03,50), ylim=range(d$residual_factor), log="x", xlab="", ylab="one-factor residual", axes=FALSE)
axis(1,at=c(.03,.1,.3,1,3,10,50)); axis(2); box(); grid(col="#dddddd"); abline(h=0,col="#444444")
for (mv in c("SM","DE")) { z=d[d$move==mv,]; points(z$delta_draft,z$residual_factor,pch=16,col=cols[mv],cex=.7) }
mtext(expression(delta[draft]==L/d-1),side=1,outer=TRUE,line=1.5)
dev.off()

png("outputs/fig2_shape_diagnostics.png", width=1900, height=1700, res=300)
par(mfrow=c(2,1), mar=c(2.0,4.5,.8,1), oma=c(3.4,0,0,0), las=1)
plot(NA, xlim=c(.03,50), ylim=range(d$rescaled_tau/d$Theta), log="x", xlab="", ylab=expression(data/Theta), axes=FALSE); axis(2); box(); grid(col="#dddddd")
for (mv in c("SM","DE")) { z=d[d$move==mv,]; points(z$delta_draft,z$rescaled_tau/z$Theta,pch=16,col=cols[mv],cex=.7) }; legend("topleft",legend=c("SM","DE"),col=cols[c("SM","DE")],pch=16,bty="n",horiz=TRUE)
plot(NA, xlim=c(.03,50), ylim=range(d$residual_factor), log="x", xlab="", ylab="one-factor residual", axes=FALSE); axis(1,at=c(.03,.1,.3,1,3,10,50)); axis(2); box(); grid(col="#dddddd"); abline(h=0,col="#444444")
for (mv in c("SM","DE")) { z=d[d$move==mv,]; points(z$delta_draft,z$residual_factor,pch=16,col=cols[mv],cex=.7) }; mtext(expression(delta[draft]==L/d-1),side=1,outer=TRUE,line=1.5)
dev.off()

z <- d[d$delta_draft < .3,]
lg <- small[small$model=="A+B*log(1/delta)",]
pw <- small[small$model=="C*delta^(-p)",]
xx <- exp(seq(log(min(z$delta_draft)*.9),log(.3),length.out=300))
svg("outputs/fig2_small_delta_log_vs_power.svg", width=6.4, height=4.2, pointsize=10)
par(mar=c(4.2,4.5,1,1),las=1)
plot(z$delta_draft,z$rescaled_tau,log="x",pch=16,col=cols[z$move],xlab=expression(delta[draft]),ylab=expression(paste("rescaled ",tau)),axes=FALSE)
axis(1); axis(2); box(); grid(col="#dddddd")
lines(xx,lg$A_or_C+lg$B_or_exponent*log(1/xx),lwd=2)
lines(xx,pw$A_or_C*xx^(-pw$B_or_exponent),lwd=2,lty=2,col="#777777")
legend("bottomleft",legend=c("digitized points","log fit",sprintf("power fit, p = %.3f",pw$B_or_exponent)),pch=c(16,NA,NA),lty=c(NA,1,2),col=c("#555555","#111111","#777777"),bty="n")
dev.off()

png("outputs/fig2_small_delta_log_vs_power.png", width=1800, height=1200, res=300)
par(mar=c(4.2,4.5,1,1),las=1)
plot(z$delta_draft,z$rescaled_tau,log="x",pch=16,col=cols[z$move],xlab=expression(delta[draft]),ylab=expression(paste("rescaled ",tau)),axes=FALSE); axis(1); axis(2); box(); grid(col="#dddddd")
lines(xx,lg$A_or_C+lg$B_or_exponent*log(1/xx),lwd=2); lines(xx,pw$A_or_C*xx^(-pw$B_or_exponent),lwd=2,lty=2,col="#777777")
legend("bottomleft",legend=c("digitized points","log fit",sprintf("power fit, p = %.3f",pw$B_or_exponent)),pch=c(16,NA,NA),lty=c(NA,1,2),col=c("#555555","#111111","#777777"),bty="n")
dev.off()
