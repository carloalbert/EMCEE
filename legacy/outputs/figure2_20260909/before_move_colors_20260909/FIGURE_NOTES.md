# Figure 2 assembled and uploaded on 2026-09-09

The user requested the bimodal 0--200-sweep ACF on the left (the right panel
of the short-lag comparison, without the zoom or fitted overlays), and the
less extreme Rosenbrock ACFs on the right. The Rosenbrock selection is
sigma2=0.1 with L=10,50, using the first-coordinate population mean.

`scripts/plot_figure2.R` builds `figure2.pdf` from the existing bimodal and
Rosenbrock ACF CSVs. No simulations or estimators were changed. The left panel
has a linear lag axis and logarithmic ACF axis. The right panel has logarithmic
axes, retaining the original signal-resolution display rule: positive ACF
above two SEs, with the tail stopped after six consecutive unresolved saved
lags. The shaded bands are +/-1.96 replica Monte Carlo SE. All signed source
estimates remain in their original CSVs. No asymptotic fit is plotted.

The bimodal runs have 128 stationary replicas per move and the selected
Rosenbrock runs have 64 per move/population setting. Every replica has 262144
sweeps. Parameters and the curve colors are stated in the updated caption.

Uploaded `figures/figure2.pdf` to the Overleaf project
https://www.overleaf.com/project/67092d921423f781edd16d71 and replaced only
the figure environment with label `fig:nonGaussian`. The original figure
block is in `overleaf_figure2_before.tex`; the new block is in
`overleaf_figure2.tex`. A source comparison verified that all text outside
this figure environment was unchanged. Old figure assets were not removed.
Fig. 1 and Fig. 3 were not updated on Overleaf in this operation.

Compilation succeeded: build `1a08558f292-5414cbc77f0189cf`. The downloaded
nine-page paper was inspected; Fig. 2 and its new caption appear on page 8.
`overleaf_compiled_page.png` records the rendered page. The standalone PDF
was also rendered and checked as `figure2.png`.
