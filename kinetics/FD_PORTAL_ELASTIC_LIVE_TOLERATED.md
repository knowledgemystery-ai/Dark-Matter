# Re-evolve two reciprocal witnesses with a bounded frozen heat trace

Take the prescribed 1e-6 and 1e-7 relative heat-trace limits sampled at
129 points. Keep the integrated frozen heat, endpoint kinetic energy
and pressure constraints, and re-evolve both signs of each normalized
reciprocal ±1% rate witness. The actual comparison is the reconstructed
odd warm response at the original 10.7 MeV checkpoint of the native
512 × 32 evolution; snapshots continue to 9.8 MeV.

| Frozen trace tolerance | Predicted frozen odd | Native frozen odd | Live odd / original finite-feedback magnitude |
|---:|---:|---:|---:|
| 1e-6 | 1.53858e-16 | 1.53830e-16 | 0.62860 |
| 1e-7 | 3.96083e-17 | 3.96141e-17 | 0.16106 |

The high-resolution witness is not retuned to the native time quadrature:
the residual integrated frozen heat change is about 1.49e-8 and 1.46e-10
of its own baseline in these two runs, respectively. These are changes
in global frozen heat, not the imposed pointwise local-activity limits.
The live even warm changes are below 8e-22 in the native normalization;
each energy ledger is checked independently.

This is a sensitivity test with declared kernel perturbations and
a frozen sampled heat condition, not a measured uncertainty interval,
a bound on the time-continuous live heat trace, or a scalar result.

~~~sh
export PYTHONPATH=kinetics OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python -W error -m unittest -v test_fd_portal_elastic_live_tolerated
for tag in 1e6 1e7; do
  for strength in -.01 .01; do
    python -W error kinetics/fd_portal_finite_nonthermal_bath.py "$EOS_FILE" \
      kinetics/results/fd-portal-post-transition-direct-2026-11-29.json \
      --n 512 --segments 32 --fine --rate-one --stop-temperature .0098 --extra-panels 12 \
      --export-profile --elastic-witness "kinetics/results/fd-portal-elastic-tolerated-witness-${tag}-2026-11-29.json" \
      --witness-strength "$strength"
  done
done
~~~
[Verified odd responses and source snapshots](results/fd-portal-elastic-live-tolerated-2026-11-29.json).
