# Admit a closed parent for the original q/E collision geometry

The [fixed-parent supply diagnostic](ONE_TO_TWO_Q_FIRST_PARENT_BURDEN.md) measures demand, not how the parent distribution responds. This variant adds a massive fermion receiver for the mother while leaving the admitted G180 q/E events and two massless receiving charts unchanged. Use positive interpolation between volume-mean mother energies. Deposit each signed event once into each daughter and with opposite sign into the mother. That gives two exact number invariants, (N_A+N_\phi) and (N_A+N_\chi), and one exact total-energy invariant. In the reverse direction, the scalar and daughter are removed while the mother is filled. A two-stage trajectory would use this same signed event cap; the present document does not claim such a trajectory has been completed.

- Setting the parent at nodal FD gives the original held-parent event rates to (3.3×10^{-15}) of gross on all three independent parent resolutions (96, 144, 216). Nodal FD preserves the exact interpolated event odds; its finite-grid total number differs from an independent continuous parent integral by −0.419%, −0.158%, and −0.063% respectively. The source cutoff remains p/T≤26 even though the receiver extends to 32 so that every active event lies inside its mean-energy support.
- Nonzero chemical potentials obeying `µ_A=µ_chi+µ_phi` give event balance to (5.6×10^{-15}) of gross. Both empty/full fermion capacity faces and the empty scalar face point inward.
- A deliberately strongly limited step removes 32–35% of gross activity and still closes both number changes and total energy (absolute defects below (6×10^{-13}) on the stress test). No clipping is used.

This verifies a conservative finite closed *numerical fixture*, not a parent replenishment model, FRW evolution, or a prediction of physical abundance. Before interpreting a new finite endpoint, match the old clock and refine both time and the live-parent chart.

From `kinetics/`:

    export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
    python -W error one_to_two_q_first_live_parent.py |
      cmp - results/one-to-two-q-first-live-parent-static-2026-11-29.json
    python -W error -m unittest test_one_to_two_q_first_live_parent
