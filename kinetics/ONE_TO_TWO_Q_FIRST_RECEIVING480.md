# Extend the fixed-parent uniform ladder to G480

The [independently admitted uniform G480](ONE_TO_TWO_Q_FIRST_SHELL_PROBE.md) uses adapted q/E nodes, the same prescribed original fixed bath, xi=.99, tGamma=.02, and the two 8,000/16,000 time schedules. The [factorized stage](ONE_TO_TWO_FACTORIZED_CAPACITY_FULL_REPLAY.md) is checked against the old capacity stage in local G480 empty/stressed fixtures before the evolution. Paired number and signed parent-energy reclosure pass for both schedules, with no limiter activity.

G480 yields **N/T³=.00873706131** at 16,000 steps, about 2.65% above [G360](ONE_TO_TWO_Q_FIRST_RECEIVING360.md) and 0.738% below the [tapered G285](ONE_TO_TWO_Q_FIRST_TAPERED_FLOW.md). Doubling the step count changes its number by only 4.83e−7 relative. Its cold fraction below q=.003 is .97378193 and mean q is .0295182 on the constant-occupation shell convention. The closeness of the uniform and tapered totals is encouraging, but it is not a continuum convergence order, a proof that their sub-shell shapes agree, or a physical abundance determination. Both are fixed-parent trajectories.

From `kinetics/`:

    export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
    d=2026-11-29; old=2026-11-28
    python -W error one_to_two_q_first_refined_flow_receipt.py uniform \
      "results/q-first-refined-uniform-$d" "results/one-to-two-q-first-shell-probe-$old.json" \
      "results/one-to-two-q-first-receiving-flow-$old.json" --packed |
      cmp - "results/one-to-two-q-first-refined-uniform-$d.json"
    python -W error one_to_two_q_first_factorized_receiving480.py 16000
