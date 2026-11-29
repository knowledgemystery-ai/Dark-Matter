# Separate parent number from energy at the same archived daughters

After the [shape-only reset](ONE_TO_TWO_Q_FIRST_PARENT_MOMENT_RESET.md), vary the active parent number and energy independently, taking either the current closed value or the initial value for each moment. In each case choose the unique positive-temperature FD fit to those moments. Leave inactive cells unchanged and hold both daughter distributions at their exact closed tΓ=.02 values. Three starts, analytic moment Jacobians, and the independent parent-reset endpoints audit this controlled four-corner experiment.

| Parent FD moments | Total scalar slope, finer endpoint |
|---|---:|
| Both current | .5584122 |
| Initial number, current energy | 1.1877963 |
| Current number, initial energy | .9869702 |
| Both initial | 1.6458103 |

From the current-moment corner, restoring number alone adds .629384 and restoring energy alone adds .428558. The four-corner interaction is +.029456, so the two changes alone do not add exactly to the total +1.087398. The direct q<.003 slopes show the same ordering. These are instantaneous numerical contrasts conditional on holding the archived daughters fixed. They are neither causal allocations for the whole trajectory nor estimates of a physical replenishment or heating rate.

From `kinetics/`:

    export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
    python -W error one_to_two_q_first_parent_bulk_cross.py results |
      cmp - results/one-to-two-q-first-parent-bulk-cross-2026-11-29.json
    python -W error -m unittest test_one_to_two_q_first_parent_bulk_cross
