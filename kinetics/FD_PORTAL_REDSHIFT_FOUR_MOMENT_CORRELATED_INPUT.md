# Independent and correlated errors behave differently in the same four-moment fit

Keep the fixed before-state and perturb the four measured increments in the [same illustrative closure](FD_PORTAL_REDSHIFT_PRESSURE_CLOSURE.md). The derivative of the fitted-to-direct tail-increment ratio with respect to the four fractional input errors (number, kinetic energy, pressure, speed-squared numerator) is approximately (−0.0474, 28.5353, −32.7027, 5.2731). The entries are analytical covariance responses, cross-checked by independent endpoint fits with signed 0.1% perturbations under two momentum rules.

The exact-input ratio is 1.05869. Changing all four increments together by ±1% moves it only to 1.04811 or 1.06927. In contrast, apply the sign pattern (−,+,−,+) or its negative, with the same 1% magnitude in each component: the ratios are 1.72238 and 0.39128. This is the steepest signed direction in the **linear** componentwise error box, then evaluated by actual nonlinear refits. It is not a claim about the global nonlinear extrema.

The contrast is due to cancellation between the pressure and kinetic-energy responses along the common mode. It means one should not transfer the [pressure-only result](FD_PORTAL_REDSHIFT_FOUR_MOMENT_INPUT_SENSITIVITY.md) to every error structure. These are errors in small **increments**, not total physical moments, and no measured covariance or observational error is assumed.

```sh
cd kinetics
OPENBLAS_NUM_THREADS=1 python -W error fd_portal_redshift_four_moment_correlated_input.py \
 results/fd-portal-redshift-four-moment-shape-2026-11-29.json \
 results/fd-portal-post-transition-direct-2026-11-29.json
```
