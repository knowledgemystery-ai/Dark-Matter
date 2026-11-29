# Add a momentum-slope bound to the continuous reciprocal box

The preceding continuous witness has piecewise bilinear rate
coefficients but does not constrain how quickly they change in
momentum. At the same 257 frozen heat points, impose explicit
bounds on both momentum-direction slopes. The per-knot inequalities
use the actual knot spacing, not an equal step for each adjacent
bin. Convex interpolation and reciprocity preserve these component
bounds throughout the rectangular cells, up to the piecewise
derivative at knot lines.

| Maximum fractional rate slope per unit of dimensionless q | Attainable signed warm shift |
|---:|---:|
| 0.0003 | 0.011629% |
| 0.001 | 0.038474% |
| 0.003 | 0.095742% |
| No declared slope cap | 0.184337% |

All are in the same imposed ±1% value box, with the same frozen
integrated moment conditions. The archived witnesses match fitted
heat points to about 1.7e-12 of local absolute bin activity. These
are explicit model restrictions, not measured smoothness priors
or a continuous-time/live heat bound.

~~~sh
export PYTHONPATH=kinetics OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python -W error -m unittest -v test_fd_portal_elastic_bilinear_lipschitz
cat kinetics/results/fd-portal-elastic-bilinear-128-25-2026-11-29.json.gz.part* | gzip -dc >/tmp/bilinear-native.json
cat kinetics/results/fd-portal-elastic-combined-heat-collocation-2026-11-29.npz.part* >/tmp/heat-collocation.npz
cat kinetics/results/fd-portal-elastic-combined-heat-midpoint-2026-11-29.npz.part* >/tmp/heat-midpoint.npz
python -W error kinetics/fd_portal_elastic_bilinear_lipschitz.py /tmp/bilinear-native.json /tmp/heat-collocation.npz /tmp/heat-midpoint.npz
~~~
[Slope-restricted witness table](results/fd-portal-elastic-bilinear-lipschitz-2026-11-29.json).
