# Change the assumed correlation in the softened moment fit

Hold number and kinetic-energy increments exact, and soften the pressure and squared-speed constraints for the same prescribed source. The penalty uses a synthetic two-by-two covariance with equal relative variances and correlation −0.9, 0, or +0.9. In each case the scale is matched to its weakest generalized conditional Gram direction. The overall penalty scale is therefore **not held fixed** when the assumed correlation changes.

| Assumed correlation | Nominal tail/direct | Common-sign ±1% corners | Opposite-sign ±1% corners |
| ---: | ---: | ---: | ---: |
| −0.9 | 0.95447 | 0.80775–1.10131 | 0.76380–1.14538 |
| 0 | 0.95124 | 0.80717–1.09545 | 0.76438–1.13836 |
| +0.9 | 0.94497 | 0.80608–1.08400 | 0.76560–1.12461 |

The diagonal case reproduces strength one of the [previous comparison](FD_PORTAL_REDSHIFT_SOFT_MOMENT_FIT.md). Rescaling by each weakest direction makes these finite results fairly similar, but does not erase the difference between common and opposed perturbations. Positive slope and exact hard moments are checked for every case. This is not evidence for a measured correlation, universal insensitivity, or a statistically optimal penalty.

```sh
cd kinetics
OPENBLAS_NUM_THREADS=1 python -W error fd_portal_redshift_soft_covariance_stress.py \
  results/fd-portal-redshift-four-moment-shape-2026-11-29.json \
  results/fd-portal-post-transition-direct-2026-11-29.json
```
