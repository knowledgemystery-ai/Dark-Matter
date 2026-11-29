# Hold a sampled heat trace, not just its integrated value

Use one set of constant reciprocal elastic bin multipliers for the
whole frozen chart and the same stipulated ±1% box. The original
controlled integrals are retained. Compare an integrated-only heat
constraint with additional constraints on the local heat at every
sample. Normalize each local heat row by its sum of absolute bin
contributions. Solve in the retained numerical row space and
independently check all original rows and the scaled numerical dual.

| Heat samples | Basis rank | Warm shift with sampled heat held |
|---:|---:|---:|
| 17 | 19 | 0.52351% |
| 33 | 35 | 0.37454% |
| 65 | 67 | 0.07517% |
| 129 | 130 | 0.00000229% |

The integrated-only witness still gives around 0.816% warm shift,
with local heat leakage near 9.5e-4 of local bin activity. At 129
evaluation points, heat-null witnesses trained on 17, 33 and 65
points leak up to 8.44e-5, 2.87e-5 and 1.75e-6 at held-out points,
despite training residuals near 1e-11. The table therefore does not
certify continuous heat matching, nor prove continuum uniqueness.
The exact-heat calculation is sensitive to sampled row count and
conditioning.

At 129 samples, **allowing** relative heat leakage 1e-8, 1e-7,
1e-6, 1e-5, and 1e-4 gives warm shifts around 0.01063%, 0.05237%,
0.20342%, 0.43621%, and 0.71806%, respectively. Adjacent bin
smoothness is a separate prior: at 65 heat samples a 0.25% maximum
rate difference between adjacent bins reduces the residual warm
shift from 0.07517% to 0.01726%. These are discrete stress scenarios,
not physical bounds on the scattering rates or a live correction.

~~~sh
export PYTHONPATH=kinetics OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python -W error -m unittest -v test_fd_portal_elastic_time_local_box
python -W error kinetics/fd_portal_elastic_time_box.py "$EOS_FILE" \
  kinetics/results/fd-portal-post-transition-direct-2026-11-29.json --segments 64
python -W error kinetics/fd_portal_elastic_box_smoothness.py \
  kinetics/results/fd-portal-elastic-time-local-tape-64-2026-11-29.json.gz
python -W error kinetics/fd_portal_elastic_box_tolerance.py \
  kinetics/results/fd-portal-elastic-time-local-tape-128-2026-11-29.json.gz
~~~
[Moment controls and native sample tapes](results/fd-portal-elastic-time-local-summary-2026-11-29.json).
