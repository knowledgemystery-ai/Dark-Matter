# Allow the parent to evolve on the same G180 daughter chart

Use the [closed-parent admission](ONE_TO_TWO_Q_FIRST_LIVE_PARENT_STATIC.md) with 216 parent momentum shells; keep the exact 180-bin daughter and scalar chart, q/E nodes, initial ξ=.99 daughter, original event rates at the initial thermal parent, and fixed tΓ clocks. The parent is neither refilled nor held at equilibrium. The two conserved number combinations and total energy reclose for both step counts; entropy increases at each written checkpoint and the limiter never acts.

| Clock | Held-parent scalar N/T³ | Evolving closed-parent scalar N/T³ | Closed/held |
|---:|---:|---:|---:|
| .01 | .0001251039893 | .0001247010740 | .9967794 |
| .02 | .0065972749199 | .0035861391715 | .5435789 |

At the latter clock allowing the parent to change lowers the scalar number by **45.642%** despite lowering the *total* parent number by only **0.9840%** and parent energy by **1.259%**. The signed parent number removed is not uniformly distributed: the p/T range 4–6 loses about 1.692% of its original count under fractional shell accounting, and the range below 1 loses 0.164%. This is an integrated parent ledger, distinct from the earlier [same-state tangent](ONE_TO_TWO_Q_FIRST_PARENT_FEEDBACK_TANGENT.md). It demonstrates that the held-parent approximation matters for this particular numerical case and clock; it cannot be corrected by the bulk depletion percentage alone.

The two time schedules give numbers within (7.90×10^{-7}) at .02; the exact final total energy changes by about (3.0×10^{-15}) in T units. This does not control daughter receiving-grid convergence, independent parent spatial refinement, realistic replenishment, or expansion. The late point is not a prediction of cosmological yield.

From `kinetics/`:

    export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
    old=2026-11-28; d=2026-11-29
    python -W error one_to_two_q_first_live_parent_receipt.py \
      "results/q-first-live-parent-$d" "results/one-to-two-q-first-flow-$old.json" \
      "results/one-to-two-two-geometry-late-$old.json" --packed |
      cmp - "results/one-to-two-q-first-live-parent-flow-$d.json"
    python -W error one_to_two_q_first_live_parent_flow.py 16000 \
      "results/one-to-two-q-first-live-parent-static-$d.json" /tmp/dm-live-216-resume
    python -W error -m unittest test_one_to_two_q_first_live_parent_flow
