# Evolve a continuous reciprocal witness on two radial meshes

Use the 25-knot bilinear reciprocal witness for the held 129-point
frozen heat trace. The elastic correction is continuous in both
momentum legs, finite within the declared ±1% box, and shared by
forward and reverse events. The original piecewise-bin default and
the previous loader return format are unchanged.

The frozen odd warm response at the original 10.7 MeV checkpoint
is 3.7618463e-16 on both the 512 and 1024 interval radial grids.
The independent frozen 128-panel prediction is 3.7618413e-16. The
native frozen integrated heat changes by about ±8.6e-14 of its own
baseline. At fixed angular/time quadratures, the **evolved** odd warm
response is 1.53996 and 1.54223 times the original finite warm
feedback magnitude on the two meshes. All four retained 9.8 MeV
snapshots preserve their individual true energy checks.

The declared stress is not a measured elastic uncertainty, a
continuously fixed or live heat-trace condition, or a scalar
calculation. The kit records one particular continuous reciprocal
witness and a direct comparison with the solver checkpoints.

~~~sh
export PYTHONPATH=kinetics OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python -W error -m unittest -v test_fd_portal_elastic_bilinear_live
for strength in -.01 .01; do
  python -W error kinetics/fd_portal_finite_nonthermal_bath.py "$EOS_FILE" \
    kinetics/results/fd-portal-post-transition-direct-2026-11-29.json \
    --n 512 --segments 32 --fine --rate-one --stop-temperature .0098 --extra-panels 12 \
    --export-profile --elastic-witness kinetics/results/fd-portal-elastic-bilinear-live-witness-2026-11-29.json \
    --witness-strength "$strength"
done
~~~
[Two radial meshes, verified paired snapshots and frozen prediction](results/fd-portal-elastic-bilinear-local-live-2026-11-29.json).
