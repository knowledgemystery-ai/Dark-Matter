# Audit the fitted spectra beyond the q=8 example

Reconstruct the four exact positive fits used for the same prescribed nonthermal correction: two-moment FD, three-moment with squared speed, three-moment with pressure, and all four moments. Verify each fit's own moment constraints and evaluate its predicted increment in the same seven smooth windows. For each physical observable the normalized window L1 error is the sum of absolute fitted-minus-direct window increments divided by the sum of absolute direct increments.

The fitted kinetic-energy increments below are divided by the direct values at each smooth lower threshold, not by the total energy in that tail.

| Fit | q>4 | q>8 | q>16 | q>32 |
| --- | ---: | ---: | ---: | ---: |
| Two | 0.9383 | 0.4395 | 0.1203 | 0.0630 |
| Speed | 1.0644 | 0.8669 | 0.4363 | 0.2709 |
| Pressure | 1.0604 | 0.9261 | 0.5452 | 0.3679 |
| Four | 0.9968 | 1.0587 | 0.6032 | 0.3677 |

The four-moment fit has the lowest normalized window error for kinetic energy, pressure, and squared-speed numerator. The pressure fit has the lowest such number error. Even the best q>32 result recovers under 37% of a tiny reference increment, about 9.89e-8 GeV per original dark count. Agreement at q>4 or q>8 is not evidence that the extreme tail is recovered. No one fit wins every check here, and this audit does not establish a ranking for other sources.

```sh
cd kinetics
export OPENBLAS_NUM_THREADS=1
p=results; d=2026-11-29
python -W error fd_portal_redshift_held_window_audit.py \
 "$p/fd-portal-redshift-moment-only-spectral-response-$d.json" \
 "$p/fd-portal-redshift-three-moment-shape-$d.json" \
 "$p/fd-portal-redshift-pressure-closure-$d.json" \
 "$p/fd-portal-redshift-four-moment-shape-$d.json" \
 "$p/fd-portal-post-transition-direct-$d.json"
```
