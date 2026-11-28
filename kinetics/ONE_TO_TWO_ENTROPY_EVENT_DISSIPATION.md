# Interior free-energy dissipation of the common-event trial

For the [separate entropy-variable event operator](ONE_TO_TWO_ENTROPY_EVENT_TRIAL.md), take the fixed-bath (T=1) free energy of the two daughter distributions. Each fermion term is c log c+(1−c) log(1−c)+Eχ c; each boson term is p log p−(1+p) log(1+p)+Eφ p. Each term carries the original receiving-shell volume. This test assumes strictly interior occupations.

The gradient summed at the receiving stencil is the event energy plus the interpolated fermion log odds minus the interpolated boson quantum odds. It equals the negative log ratio of the physical forward F and inverse B factors. The common event rate is proportional to F−B. Consequently the free-energy derivative is a sum of nonpositive terms −(F−B) log(F/B) with positive event weights. This is a property of the candidate with full stimulation and inverse reaction, not of its no-stimulation diagnostic or the stock receiving-bin operator.

Three independent evaluations, the shell gradients dotted with the deposited RHS, the interpolated affinity dotted with rates, and gross forward/inverse log ratios, agree on all 24 finite states to under 4.54 × 10⁻¹⁶ of the gross comparison scale. These include each common thermal state, seeded random interior states, and archived stimulated trajectories made strictly interior using the explicitly recorded 2 × 10⁻¹³ floor. Nonthermal cases in this check dissipate strictly. No assertion is made about differentiability at empty/full boundaries, long-time numerical stability, or a physical/production result.

From `kinetics/`:

    d=2026-11-28
    python -W error one_to_two_entropy_event_dissipation.py \
      "results/fixed-bath-partial-burst-traces-$d" |
      cmp - "results/one-to-two-entropy-event-dissipation-$d.json"
    python -W error -m unittest test_one_to_two_entropy_event_dissipation
