# Resolve weak occupation feedback without subtracting different grids

This test evolves only timelike charged-lepton vacuum pair creation and
inverse removal on the already prescribed post-transition Hubble and
temperature chart, from visible 47.67 to 10.7 MeV. The bath and Hubble
rate do not react to the dark occupation, elastic scattering is absent,
and the initial comoving occupation is freely redshifted FD.

For each time anchor, compress the positive four-subevent deposition
into symmetric incidence matrices for production and inverse removal.
The diagonal is counted twice because each pair deposits or removes two
particles. The parent-energy weighted matrices independently retain the
original energy before pivot projection. Matrix interpolation between
time anchors preserves positive coefficients. A frozen occupation and all
evolutions use the **same** spatial and time discretization.

For cell phase volume V, an occupation f, u = 1-f and positive matrices
F and R, the source has the form (u*(F@u) - f*(R@f))/V. About the frozen
state it is exactly a quadratic polynomial in the perturbation. Accumulate
that perturbation directly. Keep analytical first- and second-order
controls: on each interpolation panel the frozen source is linear in
time; the leading perturbation is quadratic; the Jacobian applied to it
is cubic and integrates exactly with two Gauss nodes. As a separate
time-step check use nonautonomous SSPRK(3,3), with a forward-Euler Pauli
gate at every stage, as well as adaptive DOP853.

At the reference coupling, the relative finite correction to the linear
increment is -2.704e-5 for the total number, -2.434e-5 for total endpoint
kinetic energy, and -3.359e-5 for the smooth q>32 endpoint kinetic band
(512 radial intervals and 128 time panels). These fractions are of the
*linear perturbation*, not of the total initial particle count or energy.
Doubling the collision-rate multiplier from 1 up to 8 multiplies the correction
by about four, and the analytic quadratic term tracks the finite result.
Holding the time resolution fixed while doubling the radial resolution, or
holding the radial resolution fixed while doubling the time resolution,
moves these fractional corrections by less than 0.06% of their sizes.
The finest same-case SSP and DOP estimates agree within 7e-8 **relative
to the small correction**. The exact analytic time-polynomial ledgers
reproduce the independently evolved linear and tangent vectors to
roundoff. A third control with finer event quadrature agrees at the
compared grid, independently of the time and radial ladders.

The best matched-control linear result still differs from the published
direct linear source by +0.0096% in total number, +0.0088% in endpoint
kinetic energy, and +0.0210% in q>32 endpoint kinetic energy. Those absolute
grid differences are larger than the paired nonlinear corrections above.
The result establishes the leading weak feedback **within the matched
discretizations**; it does not resolve an absolute continuum nonlinear
correction by subtraction from a different reference.

This isolates nonlinear occupancy feedback inside the projected vacuum
pair model. Its effect may be smaller than the absolute discrepancy
between the projected linear source and the archived direct linear
source. Even a stable same-grid difference does not by itself establish
that dispersion in the absolute full-spectrum solution is of that size.
The forward and inverse energy projection errors are kept separate and
are not asserted to vanish on a finite grid. No inference is made about
halo structure, full thermal feedback, final dark matter abundance, or
CLASS.

Reproduction from this PR with the exact normalised EOS:

~~~sh
export PYTHONPATH=kinetics OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python -W error -m unittest -v test_fd_portal_fixed_chart_pair_feedback
python -W error kinetics/fd_portal_fixed_chart_pair_feedback.py "$EOS_FILE" \
  kinetics/results/fd-portal-post-transition-direct-2026-11-29.json \
  kinetics/results/fd-portal-redshift-first-order-pair-source-2026-11-29.json \
  --cells 512 --segments 128
~~~

[Full case data](results/fd-portal-fixed-chart-pair-feedback-2026-11-29.json).
