# Repeat the heat-trace check with continuous reciprocal coefficients

Replace the hard-bin multipliers by a continuous piecewise bilinear
function of the two ordered momentum legs. Each event evaluates a
convex combination of knot coefficients, so the ±1% range and the
pair reciprocity are preserved. Use 13 knots and the nested 25-knot
mesh obtained by splitting every interval. The exact frozen
observables and thermal sample grid are unchanged. Interpolation
lifts a coarse solution into the fine knot space exactly.

| Sampled heat points | 13-knot warm shift | 25-knot warm shift |
|---:|---:|---:|
| 65 | 0.16958% | 0.65629% |
| 129 | 0.00017739% | 0.49736% |

The apparent warm locking is not solely a hard-bin discontinuity.
It also disappears under refinement within this continuous family,
while the old witness lifts and the exact event baselines remain
fixed. This is not evidence about every smooth microscopic kernel;
the numerical box, its knot spacing, and the discrete heat samples
are all explicit restrictions.

The raw tapes use lossless numeric-order compressed parts. The
interpolator is checked against an independent tensor oracle, and
archived objectives and local heat constraints are re-evaluated.

~~~sh
export PYTHONPATH=kinetics OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python -W error -m unittest -v test_fd_portal_elastic_bilinear_basis
python -W error kinetics/fd_portal_elastic_bilinear_basis.py "$EOS_FILE" \
  kinetics/results/fd-portal-post-transition-direct-2026-11-29.json \
  --segments 128 --split-bins --tape /tmp/bilinear-128.json
~~~
[Nested witnesses, heat ledgers and raw files](results/fd-portal-elastic-bilinear-basis-2026-11-29.json).
