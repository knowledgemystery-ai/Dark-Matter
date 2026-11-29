# Cross daughter refinement with a closed parent

Use the [same tapered q/E daughter chart](ONE_TO_TWO_Q_FIRST_TAPERED_FLOW.md) together with the 216-shell closed mother and compare to the [uniform-G180 pair](ONE_TO_TWO_Q_FIRST_LIVE_PARENT_FLOW.md). For the tapered pair the initial event rates agree with the held parent, and each independently integrated closed step uses the exact number and energy invariants. Both closed schedules include checkpoints and nonnegative occupancies.

| Daughters | Held parent N/T³ at .02 | Closed parent N/T³ at .02 | Closed / held |
|---|---:|---:|---:|
| Uniform G180 | .006597274920 | .003586139171 | .543579 |
| Tapered G285 | .008802012147 | .004565197005 | .518654 |

Closing the mother lowers the tapered result by **48.13%**. The daughter-taper change is +33.42% for the held parent but +27.30% for the closed one. The ratios interact: dividing the tapered closed/held ratio by the G180 ratio gives .95415, a 4.59% deviation from a multiplicative extrapolation. This crossing includes each chart's adapted event nodes; it is not pure single-coordinate refinement. The tapered closed time-step difference is 2.91e−7, and the finer trace measures absolute total energy drift of 1.11e−15. Neither chart establishes the continuum or the physical impact of a live/replenished mother.

From `kinetics/`:

    export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
    d=2026-11-29
    python -W error one_to_two_q_first_taper_live_receipt.py \
      "results/q-first-taper-live-$d" "results/one-to-two-q-first-live-parent-flow-$d.json" \
      "results/one-to-two-q-first-refined-taper-$d.json" --packed |
      cmp - "results/one-to-two-q-first-taper-live-$d.json"
    python -W error one_to_two_q_first_taper_live_flow.py 16000 \
      "results/one-to-two-q-first-tapered-cold-receiving-$d.json" /tmp/dm-taper-live-resume
