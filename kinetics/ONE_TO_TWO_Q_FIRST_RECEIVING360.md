# Extend the original fixed-bath receiver ladder to 360 shells

The [150/180/240-shell test](ONE_TO_TWO_Q_FIRST_RECEIVING_FLOW.md) failed the later receiving convergence check. This adds the independently admitted 360-shell momentum receiver with the same original conservative stage, direct q/E order-two rule per adapted piece, ξ=.99, and tΓ=.02. Exact direct-cold source accuracy, paired number and independent energy closure are verified before comparing the two full clocks. This retains the chart-adapted event partitions of the previous uniform ladder; the separate [fixed-node control](ONE_TO_TWO_Q_FIRST_FIXED_GRID_CROSS.md) isolated their effect at G150/G240.

G360 gives `N/T³=.008511494996` with 16,000 steps. Relative to G240 this is **+9.08796%**, compared with an 8,000 versus 16,000 step change of only (5.47×10^{-7}). The absolute G240→G360 increment is 0.588 times the previous G180→G240 increment, but the two shell-spacing ratios differ and these are not a fitted convergence order or extrapolated answer. The estimated fraction below q=.003 is .973087, up from .970639, using constant occupation within each shell. The mean q changes from .03294 to .03028.

The effect is smaller than the previous receiver jump but still substantial, and a converged physical yield remains unsupported. A finer uniform chart and a separately admitted tapered chart are independent comparisons, not substitutes for either a live parent or FRW.

From `kinetics/`:

    export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
    d=2026-11-29; old=2026-11-28
    python -W error one_to_two_q_first_grid_followup_receipt.py finer \
      "results/q-first-receiving-finer-$d" \
      "results/one-to-two-q-first-receiving-flow-$old.json" \
      "results/one-to-two-q-first-shell-probe-$old.json" --packed |
      cmp - "results/one-to-two-q-first-receiving-finer-$d.json"
    python -W error one_to_two_q_first_receiving360.py 16000
    python -W error -m unittest test_one_to_two_q_first_receiving360
