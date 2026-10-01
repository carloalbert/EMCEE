options(stringsAsFactors=FALSE)

root <- normalizePath(".", mustWork=TRUE)
simulation_data <- Sys.getenv("EMCEE_SIMULATION_DATA", file.path(root, "simulation_data"))
out <- file.path(root, "outputs", "dynamic_hard_edge_fk")
dir.create(out, recursive=TRUE, showWarnings=FALSE)

dyn <- read.csv(file.path(out, "summary.csv"))
continuum <- read.csv(file.path(root, "outputs", "universal_curve.csv"))
emp <- read.csv(file.path(root, "outputs", "fig2_digitized.csv"))

soft_factor <- function(move) {
  z <- emp[emp$move == move & emp$delta_draft >= 1,]
  sum(z$Theta * z$rescaled_tau) / sum(z$Theta^2)
}
factor_de <- soft_factor("DE")
factor_sm <- soft_factor("SM")
factor_avg <- mean(c(factor_de, factor_sm))

theta_at <- function(delta) {
  approx(continuum$delta_draft, continuum$Theta, xout=delta, rule=2)$y
}
dyn$theta_continuum <- theta_at(dyn$delta_draft)
dyn$dynamic_over_continuum <- dyn$theta_dynamic / dyn$theta_continuum
dyn$de_prediction_dynamic <- factor_de * dyn$theta_dynamic
dyn$sm_prediction_dynamic <- factor_sm * dyn$theta_dynamic
dyn$de_prediction_continuum <- factor_de * dyn$theta_continuum
dyn$sm_prediction_continuum <- factor_sm * dyn$theta_continuum

nearest_empirical <- function(delta, move) {
  z <- emp[emp$move == move & emp$dimension == 20,]
  j <- which.min(abs(log(z$delta_draft / delta)))
  if (abs(log(z$delta_draft[j] / delta)) < 0.025) z$rescaled_tau[j] else NA_real_
}
dyn$de_empirical_d20 <- vapply(dyn$delta_draft, nearest_empirical, numeric(1), move="DE")
dyn$sm_empirical_d20 <- vapply(dyn$delta_draft, nearest_empirical, numeric(1), move="SM")
dyn$de_dynamic_residual <- dyn$de_empirical_d20 - dyn$de_prediction_dynamic
dyn$sm_dynamic_residual <- dyn$sm_empirical_d20 - dyn$sm_prediction_dynamic
write.csv(dyn, file.path(out, "comparison.csv"), row.names=FALSE)

read_speed <- function(path, label) {
  z <- read.csv(file.path(simulation_data, "archive", "dynamic_hard_edge_runs", path, "summary.csv"))
  data.frame(delta_draft=z$delta_draft, eigen_speed=z$eigen_speed,
             theta_dynamic=z$theta_dynamic, theta_dynamic_se=z$theta_dynamic_se,
             label=label)
}
speeds <- rbind(
  data.frame(delta_draft=dyn$delta_draft, eigen_speed=1,
             theta_dynamic=dyn$theta_dynamic, theta_dynamic_se=dyn$theta_dynamic_se,
             label="production"),
  read_speed("hard_edge_speed4", "speed sensitivity"),
  read_speed("hard_edge_speed16", "speed sensitivity")
)
write.csv(speeds, file.path(out, "eigenvalue_speed_sensitivity.csv"), row.names=FALSE)

read_conv <- function(path, name) {
  z <- read.csv(file.path(simulation_data, "archive", "dynamic_hard_edge_runs", path, "summary.csv"))
  data.frame(scheme=name, delta_draft=z$delta_draft, eig_dt=z$eig_dt,
             fk_dt=z$fk_dt, npaths=z$npaths, theta_dynamic=z$theta_dynamic,
             theta_dynamic_se=z$theta_dynamic_se, acceptance=z$mean_mala_acceptance)
}
conv <- rbind(
  read_conv("hard_edge_conv_coarse", "coarse"),
  read_conv("hard_edge_conv_standard", "standard"),
  read_conv("hard_edge_conv_fine", "fine")
)
write.csv(conv, file.path(out, "timestep_convergence.csv"), row.names=FALSE)

cols <- c(continuum="#334155", dynamic="#D97706", static="#8B5CF6",
          DE="#2563EB", SM="#C2410C")

draw_main <- function(device, filename) {
  if (device == "png") png(filename, width=2400, height=850, res=220)
  if (device == "pdf") pdf(filename, width=11, height=4.1, useDingbats=FALSE)
  par(mfrow=c(1,2), mar=c(4.1,4.4,0.8,0.7), family="sans", las=1)

  plot(NA, xlim=c(0.04,1.1), ylim=c(0.95,5.2), log="xy", axes=FALSE,
       xlab=expression(delta[L]==(L-d)/d), ylab=expression(Theta))
  axis(1, at=c(.05,.1,.2,.3,.5,1), labels=c(".05",".1",".2",".3",".5","1"))
  axis(2, at=c(1,1.5,2,3,4,5)); box(bty="l")
  abline(h=c(1,1.5,2,3,4,5), col=adjustcolor("grey60",.2), lwd=.7)
  cc <- continuum[continuum$delta_draft <= 1.1,]
  lines(cc$delta_draft, cc$Theta, col=cols["continuum"], lwd=2.2)
  arrows(dyn$delta_draft, dyn$theta_dynamic-dyn$theta_dynamic_se,
         dyn$delta_draft, dyn$theta_dynamic+dyn$theta_dynamic_se,
         angle=90, code=3, length=.03, col=cols["dynamic"])
  lines(dyn$delta_draft, dyn$theta_dynamic, type="b", pch=16,
        col=cols["dynamic"], lwd=1.8)
  lines(dyn$delta_draft, dyn$theta_static_median, type="b", pch=1,
        col=cols["static"], lty=3, lwd=1.3)
  d20de <- emp[emp$move=="DE" & emp$dimension==20 & emp$delta_draft<=1.1,]
  d20sm <- emp[emp$move=="SM" & emp$dimension==20 & emp$delta_draft<=1.1,]
  points(d20de$delta_draft, d20de$rescaled_tau/factor_de, pch=18, col=cols["DE"], cex=.9)
  points(d20sm$delta_draft, d20sm$rescaled_tau/factor_sm, pch=15, col=cols["SM"], cex=.75)
  legend("bottomleft", c("MP continuum", "dynamic eigenvalues, d=20",
                         "frozen Wishart median", "DE data / soft-edge clock",
                         "SM data / soft-edge clock"),
         col=cols[c("continuum","dynamic","static","DE","SM")],
         lty=c(1,1,3,NA,NA), pch=c(NA,16,1,18,15), lwd=c(2,2,1.3,NA,NA),
         bty="n", cex=.78)

  plot(NA, xlim=c(.04,1.1), ylim=c(1.6,7.5), log="xy", axes=FALSE,
       xlab=expression(delta[L]==(L-d)/d), ylab="rescaled two-sided IAT")
  axis(1, at=c(.05,.1,.2,.3,.5,1), labels=c(".05",".1",".2",".3",".5","1"))
  axis(2, at=c(1.6,2,3,4,5,7), labels=c("1.6","2","3","4","5","7")); box(bty="l")
  abline(h=c(2,3,4,5,7), col=adjustcolor("grey60",.2), lwd=.7)
  lines(cc$delta_draft, factor_de*cc$Theta, col=cols["DE"], lwd=2, lty=2)
  lines(cc$delta_draft, factor_sm*cc$Theta, col=cols["SM"], lwd=2, lty=2)
  points(d20de$delta_draft, d20de$rescaled_tau, pch=18, col=cols["DE"], cex=.95)
  points(d20sm$delta_draft, d20sm$rescaled_tau, pch=15, col=cols["SM"], cex=.8)
  arrows(dyn$delta_draft, factor_avg*(dyn$theta_dynamic-dyn$theta_dynamic_se),
         dyn$delta_draft, factor_avg*(dyn$theta_dynamic+dyn$theta_dynamic_se),
         angle=90, code=3, length=.03, col=cols["dynamic"])
  lines(dyn$delta_draft, factor_avg*dyn$theta_dynamic, type="b", pch=16,
        col=cols["dynamic"], lwd=1.8)
  legend("bottomleft", c("DE data, d=20", "SM data, d=20",
                         "soft-edge continuum fits", "dynamic hard-edge prediction"),
         col=c(cols["DE"],cols["SM"],cols["continuum"],cols["dynamic"]),
         pch=c(18,15,NA,16), lty=c(NA,NA,2,1), lwd=c(NA,NA,2,2),
         bty="n", cex=.8)
  dev.off()
}

draw_acf <- function(device, filename) {
  if (device == "png") png(filename, width=1500, height=1100, res=220)
  if (device == "pdf") pdf(filename, width=7, height=5.2, useDingbats=FALSE)
  par(mar=c(4.2,4.5,.8,.7), family="sans", las=1)
  plot(NA, xlim=c(.02,250), ylim=c(5e-6,1), log="xy", axes=FALSE,
       xlab="dimensionless lag", ylab="FK ACF")
  axis(1, at=c(.02,.05,.1,.2,.5,1,2,5,10,20,50,100,200))
  axis(2, at=10^(-5:0)); box(bty="l")
  abline(h=10^(-5:0), col=adjustcolor("grey60",.2), lwd=.7)
  pick <- c(.05,.1,.2,.5,1)
  acols <- c("#7C3AED","#DC2626","#D97706","#059669","#2563EB")
  for (i in seq_along(pick)) {
    lab <- sub("\\.$", "", sub("0+$", "", format(pick[i], scientific=FALSE)))
    lab <- gsub("\\.", "p", lab)
    a <- read.csv(file.path(out, paste0("acf_delta_",lab,".csv")))
    keep <- a$time>0 & a$acf>0
    lines(a$time[keep], a$acf[keep], col=acols[i], lwd=1.8)
  }
  legend("topright", legend=paste0(expression(delta[L])," = ",pick),
         col=acols, lwd=2, bty="n")
  dev.off()
}

draw_speed <- function(device, filename) {
  if (device == "png") png(filename, width=1400, height=1000, res=220)
  if (device == "pdf") pdf(filename, width=6.5, height=4.8, useDingbats=FALSE)
  par(mar=c(4.2,4.5,.8,.7), family="sans", las=1)
  plot(NA, xlim=c(.045,.22), ylim=c(1.7,4.5), log="xy", axes=FALSE,
       xlab=expression(delta[L]), ylab=expression(Theta[dynamic]))
  axis(1, at=c(.05,.1,.2), labels=c(".05",".1",".2")); axis(2); box(bty="l")
  scols <- c("#D97706","#059669","#2563EB")
  for (i in seq_along(c(1,4,16))) {
    sp <- c(1,4,16)[i]
    z <- speeds[speeds$eigen_speed==sp & speeds$delta_draft<=.2,]
    arrows(z$delta_draft,z$theta_dynamic-z$theta_dynamic_se,
           z$delta_draft,z$theta_dynamic+z$theta_dynamic_se,
           angle=90,code=3,length=.035,col=scols[i])
    lines(z$delta_draft,z$theta_dynamic,type="b",pch=16,col=scols[i],lwd=1.6)
  }
  legend("bottomleft", legend=paste("eigenvalue clock",c("1x","4x","16x")),
         col=scols,pch=16,lwd=1.6,bty="n")
  dev.off()
}

draw_main("png", file.path(out, "dynamic_fk_vs_continuum_and_fig2.png"))
draw_main("pdf", file.path(out, "dynamic_fk_vs_continuum_and_fig2.pdf"))
draw_acf("png", file.path(out, "dynamic_fk_acfs.png"))
draw_acf("pdf", file.path(out, "dynamic_fk_acfs.pdf"))
draw_speed("png", file.path(out, "eigenvalue_speed_sensitivity.png"))
draw_speed("pdf", file.path(out, "eigenvalue_speed_sensitivity.pdf"))

cat(sprintf("soft-edge clock factors: DE %.9f, SM %.9f\n", factor_de, factor_sm))
cat(sprintf("wrote %s\n", out))
