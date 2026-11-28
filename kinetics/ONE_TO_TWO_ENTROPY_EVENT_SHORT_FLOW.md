# Short positive integration of the conservative event trial

Advance the [separate common-event operator](ONE_TO_TWO_ENTROPY_EVENT_TRIAL.md) only to tΓ=10⁻⁴, using an explicit convex two-stage update. Both forward-Euler substeps must remain in the physical domain before the step may be accepted; the algorithm halves an invalid substep rather than clipping an accepted state. Evaluate the event energy input independently at each active stage. Compare the time-integrated input with the actual daughter energy change, and check the increment in fermion number against generated boson number.

All twelve trials (two original grids, three seeds and two time steps) preserve positivity and the Pauli limit at every accepted stage, and the largest observed relative energy-ledger defect is 2.60 × 10⁻¹⁰ of the time-integrated gross energy. For the two seeded cases, halving the time step changes generated number by under 6 × 10⁻⁹ relative on each grid. The coarser empty-seed temporal difference is about 0.030%; its grid effect is a separate issue. This interval is an early finite integration and does not reach a burst, establish a saturated number, or resolve momentum convergence. It does not replace the original code.

From `kinetics/`:

    d=2026-11-28
    for g in 0 2; do
      python -W error one_to_two_entropy_event_short_flow.py "$g" |
        cmp - "results/one-to-two-entropy-event-short-flow-g$g-$d.json"
    done
    python -W error -m unittest test_one_to_two_entropy_event_short_flow
