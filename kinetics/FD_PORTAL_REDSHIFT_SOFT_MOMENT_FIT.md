# Soften two noisy moment increments without moving the hard ones

Hold the before shape fixed and match number and kinetic-energy increments exactly. For the after shape, minimize Fermi relative entropy from the before shape plus a quadratic penalty for pressure and squared-speed residuals, scaled by their direct increments. The regularization scale is the weakest nominal conditional Gram eigenvalue after projecting out the fixed number and energy constraints. Strength 1 tests a penalty of this scale, without choosing it against the held tail. Strength 0 means all four constraints are exact. This uses synthetic ±1% pressure and speed increment errors; it assumes no measured covariance.

| Strength | Nominal tail/direct | Four tested signed corner ratios | Worst error among the nominal and four corners |
| --- | ---: | ---: | ---: |
| 0 | 1.0587 | 0.6783–1.4378 | 0.4378 |
| 0.3 | 1.0093 | 0.7180–1.3004 | 0.3004 |
| 1 | 0.9512 | 0.7644–1.1384 | 0.2356 |
| 3 | 0.8969 | 0.8074–0.9865 | 0.1926 |
| 10 | 0.8616 | 0.8254–0.8979 | 0.1746 |

The finite corner spread shrinks, but stronger softening shifts the nominal estimate downward. Strength 10 is not a universal choice just because it reduced the worst error in this five-case set. Neither the corner tests nor the Gram eigenvalue establish a global nonlinear error bound or an observational optimum. The ultraviolet logit slope stays positive and all hard physical moments remain matched in each fit; the two quadratures independently agree.

```sh
cd kinetics
OPENBLAS_NUM_THREADS=1 python -W error fd_portal_redshift_soft_moment_fit.py \
  results/fd-portal-redshift-four-moment-shape-2026-11-29.json \
  results/fd-portal-post-transition-direct-2026-11-29.json
```
