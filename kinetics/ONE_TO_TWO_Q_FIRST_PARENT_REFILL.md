# Isolate a finite external parent refill control

Keep the same admitted G180 daughters and G216 parent chart as the [closed parent](ONE_TO_TWO_Q_FIRST_LIVE_PARENT_FLOW.md), while introducing a chosen dimensionless relaxation (dot f_A=400(f_{A,0}-f_A)) per unit tΓ. Half-refill steps use the exact convex exponential update; the collision step preserves both paired counts and energy. Account for external number and energy from the actual changes made by the two refill half-steps. At rate zero the refill step reduces bit-for-bit to the original closed update on the short fixture. The chosen rate is a numerical intervention, not a fitted physical rate.

| tΓ | Closed parent N/T³ | With refill N/T³ | Held parent N/T³ |
|---:|---:|---:|---:|
| .01 | .0001247010740 | .0001249503594 | .0001251039893 |
| .02 | .0035861391715 | .0047380018638 | .0065972749199 |

At .02 the refill yields **32.12%** more scalars than the closed model and recovers **38.25%** of the chosen gap from closed to held. The recorded external number and energy supplies are .0028985913 and .0113778975 in the corresponding initial-temperature units. Neither scalar/donor number ledger nor energy reclosure disagrees with that external record by more than (4×10^{-16}) absolute at the endpoint. Doubling the number of time steps changes the late scalar number by (1.39×10^{-6}) relative. The original receiving-chart, warm/cold taper, and physical refill uncertainties are not removed by this experiment.

From `kinetics/`:

    export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
    d=2026-11-29
    python -W error one_to_two_q_first_parent_followup_receipt.py refill \
      "results/q-first-parent-refill-$d" "results/one-to-two-q-first-live-parent-flow-$d.json" --packed |
      cmp - "results/one-to-two-q-first-parent-refill-$d.json"
    python -W error one_to_two_q_first_parent_refill.py 16000 /tmp/dm-refill400-resume \
      "results/one-to-two-q-first-live-parent-static-$d.json"
    python -W error -m unittest test_one_to_two_q_first_parent_refill
