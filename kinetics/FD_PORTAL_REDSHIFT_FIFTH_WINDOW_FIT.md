# Matching one tail window does not fix the next

On the prescribed late first-order source, keep the archived before fit and exactly match the after increments in number, kinetic energy, pressure, and the squared-speed numerator. Add one selected smooth kinetic window as a fifth constraint. The window is K times the existing sigmoid in log(q/cut), not a sharp threshold. Ratios below use the archived direct increment in each window; the fitted column is not a validation result.

| Added constraint | q>4 | q>8 | q>16 | q>32 |
| --- | ---: | ---: | ---: | ---: |
| None | 0.99676 | 1.05869 | 0.60320 | 0.36775 |
| q>4 | 1 | 1.05525 | 0.60229 | 0.36790 |
| q>8 | 1.02609 | 1 | 0.69865 | 0.47154 |
| q>16 | 0.99363 | 1.01232 | 1 | 0.73762 |
| q>32 | 0.99811 | 1.02774 | 0.81034 | 1 |

Three independent momentum rules agree on the displayed ratios. The method whitens the five exponent columns in the nominal after-state Fermi weight and continues from the four-moment shape to the exact fifth target. It checks the four physical moments, the selected window, and the positive asymptotic logit slope. The local squared tail projection residual outside the four-moment span rises from 0.845% at q>8 to 51.67% at q>32. These are basis and state diagnostics, not observational covariances.

Matching q>32 lowers the asymptotic logit slope from 1.155 to 0.513 per q. The model's smooth q>64 increment on the same finite grid grows by 7.36× relative to the original four-fit prediction; there is **no** direct archived q>64 benchmark. This demonstrates extrapolation sensitivity, not better recovery beyond the fitted window. If the q>32 increment is the target on this source, carrying its event tally is direct; a different held window or source must check predictive shape quality.

```sh
cd kinetics
OPENBLAS_NUM_THREADS=1 python -W error fd_portal_redshift_fifth_window_fit.py \
  results/fd-portal-redshift-four-moment-shape-2026-11-29.json \
  results/fd-portal-post-transition-direct-2026-11-29.json
```
