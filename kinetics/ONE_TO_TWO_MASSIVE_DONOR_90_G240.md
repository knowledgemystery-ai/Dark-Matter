# Isolate receiver resolution on the exact massive-donor event nodes

Reuse the exact 25,660 q/E events of the [.9 massive-donor G180 run](ONE_TO_TWO_MASSIVE_DONOR_FIXED_FLOW.md), including positions and weights. Change only the scalar and donor receiving chart to 240 shells and recompute the massive donor's volume-mean energy, FD seed and receiving stencils. This is a fixed-node control, not a regenerated high-order quadrature. The event-array digest is common to the raw runs.

At tGamma=.02 the finer time schedule gives .010105335397, about **5.753% above** the G180 number; the time-step change is only 2.73e−6. Despite the different total, the mass below q=.003 falls by **.702%** between .01 and .02. At .02 its signed projected slope is −.005924 and the direct-event slope agrees in sign and magnitude, while the total positive slope is +.005360. Both time schedules give the same signs. This confirms a negative cold-band rate in another receiver at those exact event nodes, not a continuum proof, location of a maximum, or statement about actual massive-daughter rates in an evolving universe.

From `kinetics/`:

    export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
    d=2026-11-29
    python -W error one_to_two_massive_donor_grid240_receipt.py \
      "results/massive-donor-90-g240-$d" "results/one-to-two-massive-donor-90-fixed-flow-$d.json" --packed |
      cmp - "results/one-to-two-massive-donor-90-g240-$d.json"
    python -W error one_to_two_massive_donor_grid240_flow.py .9 16000 \
      "results/one-to-two-massive-donor-event-stage-$d.json" /tmp/dm-mass90-grid240-resume
