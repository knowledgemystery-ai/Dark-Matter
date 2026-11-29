# Cross the daughter-clamp intervention with the fixed G180 grid

The [continuum frozen-daughter clock](ONE_TO_TWO_Q_FIRST_CONTINUUM_FROZEN_CLOCK.md) removes both daughter feedback and the receiving-grid approximation. This test instead changes only the daughter treatment on the archived 180-shell q/E chart. Restore the projected initial FD donor between both explicit substages, keeping the original positive event nodes, parent bath, initial seed, time schedules and conservative capacity rule. Count the fermions removed by the external clamp separately from the scalar ledger. The result is an open diagnostic, not a two-body physical solution.

At .01, the clamped and evolving numbers are .0001269893601 and .0001251039893 (1.01507×). At .02 the matched clamped trajectory produces .04865465377 versus .00659727492 with the evolving donor (**7.37496×**). The frozen continuum control .5974228268 is another **12.27884×** above the projected clamped result, with that second comparison also changing event quadrature and within-shell representation. The 8,000 versus 16,000 step changes are below 1.02e−5 relative at both clocks; the limiter did not act and the counted external fermion exchange matches the generated number.

The [instantaneous donor swap](ONE_TO_TWO_Q_FIRST_INSTANT_DONOR_CROSS.md) tested a held scalar state. The present diagnostic integrates over a different trajectory, so an instantaneous suppression percentage and a final-number ratio need not agree. No convergence with respect to receiving grids is implied by the clamp comparison. In particular, the projected, frozen continuum and evolving numbers must not be treated as bounds on a physical abundance.

From `kinetics/`:

    export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
    old=2026-11-28
    new=2026-11-29
    python -W error one_to_two_q_first_frozen_donor_cross_receipt.py \
      "results/frozen-donor-cross-$new" "results/one-to-two-q-first-flow-$old.json" \
      "results/one-to-two-two-geometry-late-$old.json" \
      "results/one-to-two-q-first-continuum-frozen-clock-$new.json" --packed |
      cmp - "results/one-to-two-q-first-frozen-donor-cross-$new.json"
    python -W error one_to_two_q_first_frozen_donor_cross.py 16000
