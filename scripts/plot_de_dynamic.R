root <- normalizePath(".", mustWork=TRUE)
acf <- read.csv(file.path(root, "outputs", "de_dynamic_d20_acf.csv"))
batch <- read.csv(file.path(root, "outputs", "de_dynamic_d20_batch_convergence.csv"))

draw_plot <- function(device, filename) {
  if (device == "png") png(filename, width=2200, height=900, res=220)
  if (device == "pdf") pdf(filename, width=10, height=4.2, useDingbats=FALSE)
  par(mfrow=c(1,2), mar=c(4.2,4.4,1.0,0.8), oma=c(0,0,0,0),
      family="sans", las=1)
  cols <- c("#2563EB", "#D97706", "#059669")
  labs <- c(expression(delta[L]==0.1), expression(delta[L]==1), expression(delta[L]==10))
  acfcols <- names(acf)[-1]

  plot(NA, xlim=c(1,20000), ylim=c(2e-4,1), log="xy",
       xlab="Lag (population sweeps)", ylab="Normalized ACF", axes=FALSE)
  axis(1); axis(2); box(bty="l")
  abline(h=10^(-4:0), col=adjustcolor("grey60",0.25), lwd=0.7)
  breaks <- unique(round(exp(seq(log(1), log(20001), length.out=130))))
  for (i in seq_along(acfcols)) {
    y <- acf[[acfcols[i]]]
    bx <- by <- numeric(0)
    for (k in seq_len(length(breaks)-1)) {
      take <- acf$lag >= breaks[k] & acf$lag < breaks[k+1]
      if (any(take)) {
        bx <- c(bx, exp(mean(log(pmax(acf$lag[take],1)))))
        by <- c(by, mean(y[take]))
      }
    }
    stop_at <- which(by < 5e-4)[1]
    keep <- if (is.na(stop_at)) seq_along(by) else seq_len(max(2, stop_at-1))
    lines(bx[keep], by[keep], col=cols[i], lwd=1.7)
  }
  legend("topright", legend=labs, col=cols, lwd=2, bty="n")

  plot(NA, xlim=range(batch$batch_size), ylim=c(25,175), log="x",
       xlab="Batch length (sweeps)", ylab="Two-sided IAT estimate", axes=FALSE)
  axis(1); axis(2); box(bty="l")
  abline(h=seq(25,175,25), col=adjustcolor("grey60",0.2), lwd=0.7)
  for (i in seq_along(c(0.1,1,10))) {
    dd <- c(0.1,1,10)[i]
    z <- batch[abs(batch$delta_draft-dd)<1e-9,]
    arrows(z$batch_size, z$tau_batch-z$replicate_se,
           z$batch_size, z$tau_batch+z$replicate_se,
           angle=90, code=3, length=0.035, col=adjustcolor(cols[i],0.8))
    lines(z$batch_size, z$tau_batch, type="b", pch=16, cex=0.65,
          col=cols[i], lwd=1.2)
  }
  legend("bottomright", legend=labs, col=cols, pch=16, lwd=1.5, bty="n")
  dev.off()
}

draw_plot("png", file.path(root, "outputs", "de_dynamic_d20_acf_and_iat.png"))
draw_plot("pdf", file.path(root, "outputs", "de_dynamic_d20_acf_and_iat.pdf"))
