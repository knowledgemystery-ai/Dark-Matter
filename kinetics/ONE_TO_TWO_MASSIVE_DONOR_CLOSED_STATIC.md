# Admit the three-species conservative control with a massive daughter

Combine the [massive daughter q/E scheme](ONE_TO_TWO_MASSIVE_DONOR_EVENT_STAGE.md) with a 216-shell live mother and keep separate scalar, donor and mother volume-mean energies. On each common event, the scalar and donor obtain one signed particle and the mother loses one. The volume-weighted energies of the three deposition stencils close against the same exact parent energy, leaving (N_A+N_\phi), (N_A+N_D) and total energy unchanged on the closed operator. The massive daughter's initial thermal seed is unchanged from the held-parent experiment.

For the three checked (m_D/M=0,.5,.9) cases the initial nodal mother reproduces held rates within (1.7×10^{-15}) of gross, and nonzero chemical potentials satisfying (\mu_A=\mu_D+\mu_\phi) balance all events within (5.4×10^{-15}). Both fermions' capacity faces and the scalar's empty face point inward. The absolute count/energy defects under deliberately limited finite stress steps are below (3.0×10^{-13}); that check does not imply entropy stability at arbitrary numerical step size or describe the finite trajectory.

This is a vacuum, prescribed-rest-width closed numerical fixture. It is not a rate calculation at a fixed physical matrix element, an expanding universe, or evidence for continuum resolution. See the separate [held-parent trajectories](ONE_TO_TWO_MASSIVE_DONOR_FIXED_FLOW.md); any later closed comparison must match their `tGamma` and verify entropy and full step controls as well as conservation.

From `kinetics/`:

    export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
    python -W error one_to_two_massive_donor_closed.py |
      cmp - results/one-to-two-massive-donor-closed-static-2026-11-29.json
    python -W error -m unittest test_one_to_two_massive_donor_closed
