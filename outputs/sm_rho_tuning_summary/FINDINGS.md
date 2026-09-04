# Direct stretch-move tuning away from the hard edge

We tuned the original discrete sequential stretch sampler at `delta_L=1`, so
`L=2d`, `delta_frac=0.5`.  These populations are well away from the pathological
`k=0` endpoint: the centered-Wishart parameters are `k=9` for `(d,L)=(10,20)`
and `k=29` for `(30,60)`.

Each IAT is the two-sided discrete-time IAT of the population-mean process,
measured in full ordered population sweeps and calculated using the correct
known mean zero.  The final scans used 32,768 sweeps per replica, 1,024 replicas
per point at `d=10`, and 512 replicas per point at `d=30`.  Quadratic fits were
restricted to the neighborhood of each shallow minimum.

| d | L | fitted rho | fitted a=1+rho/sqrt(d) | fitted IAT | observed acceptance |
|---:|---:|---:|---:|---:|---:|
| 10 | 20 | 3.14 | 1.994 | 140.1 | 0.419 |
| 30 | 60 | 2.58 | 1.471 | 448.5 | 0.424 |

The minima are shallow, so the fitted `rho` values should not be interpreted to
more than roughly a few tenths.  Nevertheless, two conclusions are robust:

1. The direct-IAT optimum lies above the local large-d mobility optimum
   `rho=2.13635` at these finite dimensions.
2. At both dimensions the direct optimum occurs at an observed mean acceptance
   of approximately 0.42.  As dimension increases, the required `rho` moves
   toward 2.136, consistent with the large-d prediction whose optimal mean
   acceptance is 0.4177.

At `d=10`, the result `rho approximately pi` is equivalent to the familiar
fixed stretch parameter `a approximately 2`.  This is a finite-dimensional
coincidence: with `a=2`, `rho=(a-1)sqrt(d)` grows with dimension and therefore
does not define the large-d scaling limit.

The window estimates are stable near the minima.  At `d=10,rho=3.1`, window
factors 6, 8, 10, and 12 give IATs 141.76, 141.64, 141.33, and 142.14.  At
`d=30,rho=2.6`, they give 448.92, 446.58, 447.61, and 441.63 sweeps.

The fact that the direct optimum is not exactly the maximizer of `m(rho)` means
that the slow-mode SM renormalization is rho-dependent at finite d.  It is not
consistent to apply a rho-independent factor one-half to the microscopic clock
when optimizing the discrete sampler.
