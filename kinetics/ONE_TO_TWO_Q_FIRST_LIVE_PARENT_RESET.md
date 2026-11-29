# Isolate parent feedback at the completed closed endpoint

The [closed trajectory](ONE_TO_TWO_Q_FIRST_LIVE_PARENT_FLOW.md) gave about 54.36% of the held-parent late number, but its daughters differ owing to the entire coupled history. Here keep both daughter distributions from the exact closed tΓ=.02 endpoint, and replace only the parent by the original nodal FD occupations. Independently recompute the expected difference as `w(1+b−c)(a_now−a_initial)`, and check the original held operator when using that initial parent.

At 16,000 steps the net scalar slope at the actual endpoint is .324922 per unit tΓ, versus 1.645810 after the isolated reset. The corresponding direct q<.003 slopes are .313808 and 1.634533. The present parent profiles therefore suppress about **80.26%** of the instantaneous total slope on this *same* daughter state. Nearly all of the signed difference is in direct cold events. The 8,000-step endpoint reproduces both positive slopes and the suppression. The independently decomposed difference closes to less than 6e−15 of gross.

This answers a different question from the [parent-only tangent](ONE_TO_TWO_Q_FIRST_PARENT_FEEDBACK_TANGENT.md) at a held-parent state, and from the full finite trajectories. The selected intervention measures one instantaneous rate, not how the abundance would change over time or under physical replenishment.

From `kinetics/`:

    export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
    python -W error one_to_two_q_first_live_parent_reset.py results |
      cmp - results/one-to-two-q-first-live-parent-reset-2026-11-29.json
    python -W error -m unittest test_one_to_two_q_first_live_parent_reset
