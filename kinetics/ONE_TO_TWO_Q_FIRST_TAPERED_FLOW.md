# Complete the admitted smoothly tapered receiving trajectory

The [tapered static admission](ONE_TO_TWO_Q_FIRST_COLD_TRANSITION_AUDIT.md) controlled the artificial transition peak and the warm donor error. This finite case keeps the original ξ=.99 fixed-parent physics and tΓ=.02, uses the exact static 285-shell joint cold/warm taper, and runs both 8,000 and 16,000 steps with the [independently verified factorized stage](ONE_TO_TWO_FACTORIZED_CAPACITY_FULL_REPLAY.md). Paired number, independent energy and both quantum capacities pass with no limiter activity. The raw solver and both packed output traces are included.

The tapered chart gives **N/T³ = .008802012147** at the finer time schedule. It is 12.81% above G240 and about 3.41% above the separate [uniform G360](ONE_TO_TWO_Q_FIRST_RECEIVING360.md). The temporal refinement effect on the tapered chart itself is only 4.48e−7 relative. The fraction below q=.003 is .973984 under the constant-occupation shell rule; G360 gives .973087. The mean momentum changes from .03028 at G360 to .02930. The 285-shell taper has 127,054 events versus G360's 180,104, but the different grids and stages are not a randomized runtime benchmark.

This is not a controlled change in only one variable: event knots also adapt to each receiving chart, and the numerical stages differ by an accumulation reorder independently tested on the original G180. Neither this comparison nor the static agreement certifies convergence with respect to total receiving resolution, the warm/cold split, or the physically held parent. The separate G480 check is useful for judging whether the taper's late result is reproducible on a finer uniform chart.

From `kinetics/`:

    export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
    d=2026-11-29; old=2026-11-28
    python -W error one_to_two_q_first_refined_flow_receipt.py taper \
      "results/q-first-refined-taper-$d" "results/one-to-two-q-first-tapered-cold-receiving-$d.json" \
      "results/one-to-two-q-first-receiving-flow-$old.json" --packed |
      cmp - "results/one-to-two-q-first-refined-taper-$d.json"
    python -W error one_to_two_q_first_tapered_flow.py 16000 "results/one-to-two-q-first-tapered-cold-receiving-$d.json"
    python -W error -m unittest test_one_to_two_q_first_tapered_flow
