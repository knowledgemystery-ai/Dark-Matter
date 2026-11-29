# Squared speed helps predict the tail but does not fix every momentum window

Add the count-weighted squared speed to number and kinetic energy when fitting the before and after states of the same [prescribed spectral perturbation](FD_PORTAL_REDSHIFT_FIRST_ORDER_SPECTRUM.md). The generalized Fermi ansatz is (f=[1+exp(c_0+c_1K/T_mathrm{ref}+c_2v^2)]^{-1}) with (c_1>0). The three functions in the exponent are the constrained moments. This is a positive finite-moment maximum-entropy form, not a thermal equilibrium claim or a new collision process.

Fit both states separately and compare the change in the same smooth windows. The direct kinetic increment above the smooth q=8 threshold is (1.17102\times10^{-5}) GeV per original count. The [two-moment FD refit](FD_PORTAL_REDSHIFT_MOMENT_ONLY_SPECTRAL_RESPONSE.md) captures 43.95% of it. Adding squared speed raises that to 86.69%. This does not fix the entire spectral response: for example, the intermediate window around q=2–4 has a positive prescribed number increment of (8.36\times10^{-5}) of the original count but the three-moment fit gives (-9.07\times10^{-5}). All three integrated increments still agree.

Two independent momentum quadratures agree to 6.60e-16 in the stated moment units. The dimensionless inversion has condition number about 602 for this basis; the numerical residuals verify the fit. The test shows what a specified extra observable buys in this finite example. It does not show that three moments suffice generically or that the physical dark medium thermalizes.

```sh
cd kinetics
export OPENBLAS_NUM_THREADS=1
python -W error fd_portal_redshift_three_moment_shape.py \
 results/fd-portal-redshift-pair-speed-projection-2026-11-29.json \
 results/fd-portal-redshift-elastic-speed-projection-2026-11-29.json \
 results/fd-portal-redshift-moment-only-spectral-response-2026-11-29.json \
 results/fd-portal-post-transition-direct-2026-11-29.json
```
