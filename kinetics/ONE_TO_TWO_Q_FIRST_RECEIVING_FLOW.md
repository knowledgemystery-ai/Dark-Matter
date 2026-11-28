# Later q/E fixed-bath result fails the receiving-grid convergence check

At ξ=.99 and `tΓ=.02`, compare 150, 180 and 240 momentum receiving shells in the same fixed-bath laboratory model. The 180-shell trajectory is the exact archived [two-geometry reference](ONE_TO_TWO_TWO_GEOMETRY_LATE.md); 150 and 240 are independently run with the same direct q/E order (two nodes per piece), initial FD profile, positive conservative event flow and 8,000 / 16,000 steps. All selected grids met the pre-existing `3e-5` initial cold-source screen and exact event quantum/moment checks; the excluded 100-shell static chart did not meet this screen. Event partitions are adapted to each receiving chart, so this comparison varies both receiving resolution and the q/E node partition, not receiver placement alone. See the [fixed-node static control](ONE_TO_TWO_Q_FIRST_FROZEN_NODE_PROBE.md) for that separation.

| Shells | Generated number / T³ (16,000 steps) | Relative change, 8,000 vs 16,000 | Fraction with q < .001 | Mean q |
|---:|---:|---:|---:|---:|
| 150 | .00509842590 | 1.98e−6 | 53.26% | .04990 |
| 180 | .00659727492 | 1.28e−6 | 55.55% | .03878 |
| 240 | .00780241490 | 7.82e−7 | 57.83% | .03294 |

The 240-shell number is 53.0% larger than the 150-shell number (range normalized by the maximum: 34.66%). The variation dwarfs both step-count changes and the earlier difference between event families at fixed G180 (~0.0403%). The receipt also reports the distribution at common physical q cuts using fractional shell volumes and **constant occupation inside each shell**; it makes no sub-shell continuum claim. The fixed-bath cold enhancement survives each chart, but its amount and distribution cannot be certified as spatially converged. The limited run does not establish a relic density, a physical onset time, or saturation.

From `kinetics/`:

    export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
    d=2026-11-28
    python -W error one_to_two_q_first_receiving_flow_receipt.py \
      "results/q-first-receiving-flow-$d" "results/one-to-two-two-geometry-late-$d.json" \
      "results/q-and-angle-late-traces-$d" "results/one-to-two-q-first-shell-probe-$d.json" \
      --packed | cmp - "results/one-to-two-q-first-receiving-flow-$d.json"
    python -W error -m unittest test_one_to_two_q_first_receiving_flow_receipt
