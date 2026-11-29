# Vary the warm diagnostic without changing the evolved state

Measure the same original events with several simultaneous kinetic
weights. Keep the rates, actual dark occupations, visible heat,
momentum mask and expansion unchanged; only the final observable
changes. The smooth selector is
`expit(log(q / q0) / width)` times endpoint kinetic energy. Compare
q0 of 16, 24, 32, 40 and 48 at width 0.18 in log q, and independently
vary the width at q0=32.

At the five thresholds, the total late warm feedback divided by the
matching frozen increment is approximately -2.459, -2.800, -2.941,
-2.992, and -3.011 in units of 1e-4. The separately evolved pair–elastic
mixed share of the signed combined feedback is 55.92%, 58.02%, 58.60%,
58.77%, and 58.82%, respectively. The sign and dominant mixed share
are stable over these chosen diagnostics, but the numerical magnitude
depends on the weighting. At q0=32, widths 0.12 and 0.26 produce
-3.597 and -2.470 in units of 1e-4, with mixed shares of 60.70% and
55.82%, respectively. This is not a hard warm
particle fraction, an abundance, or a transfer-function constraint.

~~~sh
export PYTHONPATH=kinetics OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python -W error -m unittest -v test_fd_portal_nonthermal_warm_family
for channels in both pair elastic; do
  python -W error kinetics/fd_portal_finite_nonthermal_bath.py "$EOS_FILE" \
    kinetics/results/fd-portal-post-transition-direct-2026-11-29.json \
    --n 512 --segments 32 --fine --rate-one --channels "$channels" \
    --warm-thresholds 16 24 32 40 48
done
~~~
For the narrower and wider q0=32 controls, use `--warm-width .12` and
`--warm-width .26` without changing the other physics.
[Matched diagnostic and width controls](results/fd-portal-nonthermal-warm-family-2026-11-29.json).
