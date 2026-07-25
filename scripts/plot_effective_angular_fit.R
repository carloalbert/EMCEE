options(stringsAsFactors=FALSE)
d <- read.csv("outputs/fig2_digitized.csv")
c <- read.csv("outputs/effective_angular_curve.csv")
s <- read.csv("outputs/effective_angular_fit_summary.csv")
cols <- c(DE="#2f806a", SM="#c65a3a")
pchmap <- c(circle=16, square=15, triangle=17, diamond=18)

png("outputs/fig2_effective_angular_best_fit_loglog.png", width=2100, height=1400, res=300)
par(mar=c(4.2,4.5,1.0,1.0), las=1)
plot(NA, xlim=c(.03,50), ylim=c(1.65,2.68), log="xy",
     xlab=expression(delta[draft]==L/d-1), ylab=expression(paste("rescaled ",tau)), axes=FALSE)
axis(1, at=c(.03,.05,.1,.2,.5,1,2,5,10,20,50), labels=c(".03",".05",".1",".2",".5","1","2","5","10","20","50"))
axis(2, at=c(1.65,1.7,1.8,1.9,2,2.2,2.4,2.6), labels=c("1.65","1.7","1.8","1.9","2.0","2.2","2.4","2.6"))
box(); grid(col="#dddddd")
for (mv in c("SM","DE")) {
  z <- d[d$move==mv,]
  for (i in seq_len(nrow(z))) points(z$delta_draft[i],z$rescaled_tau[i],pch=pchmap[z$marker[i]],col=cols[mv],cex=.8)
}
lines(c$delta_draft,c$SM_prediction,col=cols["SM"],lwd=2.4)
lines(c$delta_draft,c$DE_prediction,col=cols["DE"],lwd=2.4)
legend("topright",legend=c("SM points","DE points",sprintf("SM fit, kappa = %.3f",s$angular_coefficient),sprintf("DE fit, kappa = %.3f",s$angular_coefficient)),
       col=c(cols["SM"],cols["DE"],cols["SM"],cols["DE"]),pch=c(16,16,NA,NA),lty=c(NA,NA,1,1),lwd=c(NA,NA,2,2),bty="n")
dev.off()

png("outputs/fig2_effective_angular_best_fit_residuals.png", width=2000, height=1050, res=300)
p <- read.csv("outputs/effective_angular_fit_points.csv")
par(mar=c(4.2,4.5,1,1),las=1)
plot(NA,xlim=c(.03,50),ylim=range(p$residual),log="x",xlab=expression(delta[draft]==L/d-1),ylab="residual",axes=FALSE)
axis(1,at=c(.03,.05,.1,.2,.5,1,2,5,10,20,50));axis(2);box();grid(col="#dddddd");abline(h=0,col="#444444")
for(mv in c("SM","DE")){z=p[p$move==mv,];points(z$delta_draft,z$residual,pch=16,col=cols[mv],cex=.75)}
legend("bottomright",legend=c("SM","DE"),col=cols[c("SM","DE")],pch=16,bty="n",horiz=TRUE)
dev.off()
