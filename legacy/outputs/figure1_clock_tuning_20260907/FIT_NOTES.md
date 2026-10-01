# One-clock tuning of Fig. 1, 7 September 2026

This diagnostic uses all 46 existing points, including the four large-l runs.
It does not modify the current figure or its Overleaf copy. No simulations,
IATs, error bars in raw units, or analytical curve values were changed.
The current mathematical account remains the root README.

Fit the 23 SM observations to tau_SM/d = c_SM G(l) by weighted least squares
in the unscaled observations, with weights 1/(SE(tau)/d)^2. All l values
have exact anchors in the saved quadrature curve; no interpolation is needed.
This gives c_SM=4.396618, versus the current 4.530289. The formal sampling-only
standard error is 0.017313, but it is not an adequate total uncertainty for a
universal clock because the common-curve model does not explain the residuals.

The weighted residual sum falls from 244.90 to 185.29 (24.3% improvement).
After fitting one parameter, chi-square/dof is 185.29/22=8.42. These are
approximate diagnostics based on replica standard errors, without modeling
finite-window bias or finite-dimension theory error; they are not an exact
hypothesis test. The unweighted RMS relative discrepancy from the analytical
curve falls from 6.21% to 5.83%. The fit optimizes weighted residuals, not
that unweighted RMS, and reuses the data for evaluation.

Separate fits give c_SM=4.142 (d=10), 4.449 (d=30), and 4.525 (d=100).
Even those separate constants leave dependence on l at lower dimensions.
The effective-clock plot displays tau_SM/[d G(l)]; exact one-clock collapse
would give a horizontal line. The current 4.53 is already nearly optimal
for all d=100 points. Restricting that dimension to l>=1 gives 4.478.

A different objective, matching SM to the measured DE values at each (d,L),
gives 4.253 using the profile errors-in-both-observations criterion
sum (tau_SM-c*tau_DE)^2/(SE_SM^2+c^2*SE_DE^2). Its residual statistic remains
224.51 for 22 degrees of freedom. This is not the same as fitting the
analytical curve, since finite-dimension DE points also depart from it.

Recommendation: 4.40 is a modest global descriptive improvement for these
23 SM points. About 4.5 remains appropriate for the high-dimension asymptotic
comparison. A single clock cannot remove the resolved dimension- and l-dependent
offsets. Do not present separate per-dimension clocks as one universal factor.

Reproduction: run scripts/tune_figure1_clock.py using the NumPy runtime, then
Rscript scripts/plot_figure1_clock_comparison.R. PDFs are vector figures; PNGs
were rendered from the PDFs with pypdfium2 and visually checked. fits.json
and fit_summary.csv retain all subset results. points.csv is the candidate
with the fitted global clock; the source data remain in figure1_20260907.
