# Use separate scalar and massive donor energies in the conservative event chart

The [coordinate check](ONE_TO_TWO_MASSIVE_DONOR_Q_COORDINATE.md) gives positive events in scalar momentum q and parent energy E. A massive donor is deposited between the volume-mean **energies** of its momentum cells, computed with (p^2 dp) and (E_D=\sqrt{p^2+m_D^2}); the scalar still uses its own mean q. Both barycentric stencils sum to one and their energies add to the same parent E. Interpolate Fermi/Bose odds on these same stencils. Then common-temperature nodal occupations with opposite daughter chemical potentials give eventwise balance. The massless branch uses the already admitted q/E weights unchanged.

The G180 order-two checks at (m_D/M=0,.5,.9) give 45,598, 29,062 and 25,660 events. All sampled number and rate-weighted energy defects are below (2×10^{-16}) of gross and the common-temperature event residual below (4×10^{-15}). Empty scalar and empty/full fermion capacity faces remain inward. Deliberate finite stressed capacity steps remove 31–85% of gross activity and still close the two tested absolute count/energy defects within (4×10^{-13}). No projection clips allowed states.

The direct cold initial source resolves its continuum reference within (4.6×10^{-6}) relative for this fixture. With the finite projected donor seed the difference is larger, up to (9.4×10^{-5}). These are separate tests; neither certifies later-time receiving convergence. The prescribed vacuum rest width does not become a physical near-threshold width. This control does not address time evolution, a self-consistent parent bath, matrix elements, or a cosmological prediction.

From `kinetics/`:

    export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
    python -W error one_to_two_massive_donor_event_stage.py |
      cmp - results/one-to-two-massive-donor-event-stage-2026-11-29.json
    python -W error -m unittest test_one_to_two_massive_donor_event_stage
