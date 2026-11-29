# Matched closed and held massive-donor trajectories

Use the [three-species admission](ONE_TO_TWO_MASSIVE_DONOR_CLOSED_STATIC.md) with the same G180 daughter nodes, initial xi=.99 massive FD seed, and time schedules as the [held-mother result](ONE_TO_TWO_MASSIVE_DONOR_FIXED_FLOW.md). The 216-shell mother starts at the same nodal FD profile and evolves without external supply. Both number relations and all three signed energies reclose; sampled entropy grows. No limiter acts on the finite time schedules.

| Donor/parent mass | Closed N/T³ at .01 / .02 | Held N/T³ at .02 | Closed / held at .02 |
|---:|---:|---:|---:|
| .5 | .00406835763 / .00453922957 | .00905008424 | .501568 |
| .9 | .00474722260 / .00479455323 | .00955563949 | .501751 |

At the same tGamma=.02 allowing the mother to evolve reduces the numbers by approximately half in both tested massive cases. The negative cold-band result for .9 survives: the absolute q<.003 cold number falls from .00462013 to .00455183, and its signed late derivative is −.005677 while the total derivative is +.005446. The projection and the direct q cut agree in sign at each timestep. For .5 the cold mass increases and its late derivative is positive. Step-count changes in the late totals are 7.01e−8 (.5) and 1.21e−5 (.9), with absolute three-species budget errors below 1e−14.

This tests the held-mother assumption in a finite closed Minkowski model. It does not establish spatial convergence, calibrated decay widths/replenishment, a future maximum, or cosmological abundance.

From `kinetics/`:

    export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
    d=2026-11-29
    python -W error one_to_two_massive_donor_closed_receipt.py 90 \
      "results/massive-donor-closed-90-$d" "results/one-to-two-massive-donor-90-fixed-flow-$d.json" --packed |
      cmp - "results/one-to-two-massive-donor-closed-90-$d.json"
    python -W error one_to_two_massive_donor_closed_flow.py .9 16000 \
      "results/one-to-two-massive-donor-closed-static-$d.json" /tmp/dm-masslive90-resume
    python -W error -m unittest test_one_to_two_massive_donor_closed_flow
