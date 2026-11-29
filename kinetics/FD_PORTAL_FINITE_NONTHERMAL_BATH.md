# Couple the visible entropy, expanding background and nonthermal fermion state

Start with the same free scalar and massive-fermion zero-order
background over the late 47.67 to 10.70 MeV reference chart. Track
the accumulated visible entropy shift and comoving fermion occupation.
The scalar is an exactly redshifting spectator. At each local update,
recover the actual visible temperature by EOS inversion and recompute H
from both actual energy densities. At the original event momenta
interpolate the accumulated occupation increment on the radial mesh
and add it to the fixed free reference. The true Pauli factors, the
visible occupation, and the time conversion thus all change together.

Pair and elastic source increments are projected linearly in the local
physical energy. Check the projected energy independently against
the sum over original events before applying equal and opposite heat
exchange. The visible and dark pressure-work ledgers are integrated
separately. The original-event moment measurement is not replaced by
an extrapolated reconstructed momentum spectrum. Check [0,1] for
accepted cell occupations and retained event occupancies instead of
silently clipping an invalid solution.

Each finite SSPRK(3,3) result is compared with a frozen-temperature,
frozen-H and frozen-occupation linear calculation on the same time
points, retained support, and rate normalization. The rate multiplier
is a common factor on both collision rates, not the microscopic coupling.
Report the finite difference divided by the multiplier squared and by
the rate-one linear increment.

At 512 radial intervals and 32 panels, the finite rate-one terms
relative to their matched linear increments are -7.91311e-5
in total number, -1.32957e-4 in endpoint kinetic energy and
-2.94054e-4 in smooth q>32 endpoint kinetic energy.
The [coherent leading tangent](FD_PORTAL_COHERENT_SECOND_ORDER.md)
gives -2.94353e-4 for the last measure, a difference of about
0.10% of the small correction. Scaling the rates from one to
four changes the divided warm difference by less than 0.054%
of its size. The fine endpoint visible change at rate one is
-1.2538e-5 relative to the zero-order visible chart.

The fine projected dark count agrees with the independently
measured event count to within 8e-14 relative to the increment.
Both pressure-work residuals remain below 2.11e-5 relative to
cumulative transferred heat. At the coarser resolution those
residuals are about 2e-4. The positivity check is empirical for
these sampled time steps and rate multipliers, not an unconditional
property of interpolating a signed occupation increment.

This finite coupled control still uses the vacuum charged-lepton kernels,
retained radial support and a prescribed free scalar. It does not establish
continuum accuracy, a reheated scalar history, a relic density, or CLASS
observables.

Reproduce with pinned normalised EOS:
~~~sh
export PYTHONPATH=kinetics OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python -W error -m unittest -v test_fd_portal_finite_nonthermal_bath
python -W error kinetics/fd_portal_finite_nonthermal_bath.py "$EOS_FILE" \
  kinetics/results/fd-portal-post-transition-direct-2026-11-29.json --n 512 --segments 32 --fine
~~~
[Finite source and independent pressure-work evidence](results/fd-portal-finite-nonthermal-bath-2026-11-29.json).

## Isolate the event interpolation and time-panel sensitivities

The original default adds an interpolated occupation increment to the
local free reference. The alternate reconstructs
`expit(logit(f_free(q)) + I_q[logit(f_node)-logit(f_free,node)])`.
It reproduces the same nodal occupations, bounds the reconstructed
event factors by construction, and does not repair or clip a rejected
nodal state. The original event quadrature and projected energy update
are identical. Positivity of an event reconstruction is not a proof of
time-step positivity or of discrete entropy monotonicity.

At fixed fine angular quadrature and 512 radial intervals, replace only
the event interpolation, keeping 32 time panels and rate one. The smooth
warm coefficient is -2.938757667e-4 rather than -2.940538697e-4:
a change of +1.7810e-7 relative to the linear increment, or 0.0606% of the
absolute finite correction. The independent number and heat checks
remain within 8e-14 of the number increment and 2.11e-5 of the heat.

Keep the original interpolation but double the time panels from 32 to
64. This changes the warm coefficient by -7.0878e-8 relative to its
linear increment (0.0241% of the finite correction). The maximum over
the two absolute pressure-work residuals drops from 2.1024e-5 to
2.6535e-6 of transferred heat, about 7.92 times smaller. These separate
changes on one radial/angular grid are not extrapolations or bounds on
the continuum error, and they do not remove the free-scalar assumption.

~~~sh
python -W error kinetics/fd_portal_finite_nonthermal_bath.py "$EOS_FILE" \
  kinetics/results/fd-portal-post-transition-direct-2026-11-29.json \
  --n 512 --segments 32 --fine --rate-one --interpolation logit
python -W error kinetics/fd_portal_finite_nonthermal_bath.py "$EOS_FILE" \
  kinetics/results/fd-portal-post-transition-direct-2026-11-29.json \
  --n 512 --segments 64 --fine --rate-one
~~~
[Matched interpolation and time-panel evidence](results/fd-portal-nonthermal-interpolation-time-2026-11-29.json).

## Retained radial support, at fixed collision quadrature

Keep the original 512-interval mesh below q=64, the original 32 time
panels, fine pair/elastic quadratures, the rate-one multiplier and
occupation interpolation. At q=80 or 96 append knots on the same
asinh(q/3) grid, splitting off the short terminal interval where
needed. Recalculate the old terminal shell's control volume instead of
silently freezing a truncated volume. Changing the edge can also
reinstate events connecting a shell below the edge to one above it.
The free background and original-event observable remain unchanged.

Extending from q=64 to q=96 changes the absolute frozen and finite
warm increments by less than 4.7e-10 **relative** to their q=64 values.
The finite warm correction changes by less than 6.7e-10 **relative to
that correction**, not to the full warm increment. The largest absolute
number-ledger mismatch remains below 1e-13 relative to the number
increment, including the wider runs. This isolates the post-quadrature
radial mask; it does not test the fixed pair boost, angular, elastic
momentum quadratures, or unresolved reactions outside this model.

The deliberately narrowed q=48 run is a control. It changes only the
edge and uses the unchanged knots below that edge. It lowers the
absolute finite warm increment by 2.1871e-6 relative to q=64,
several thousand times the upward extension contrast. Report the absolute
frozen and finite source increments as well as the finite correction:
a stable ratio alone could hide changes in both numerator and
denominator.

~~~sh
for edge in 48 64 80 96; do
  python -W error kinetics/fd_portal_finite_nonthermal_bath.py "$EOS_FILE" \
    kinetics/results/fd-portal-post-transition-direct-2026-11-29.json \
    --n 512 --segments 32 --fine --rate-one --q-max "$edge"
done
python -W error -m unittest -v test_fd_portal_nonthermal_support
~~~
[Matched radial-mask sensitivity](results/fd-portal-nonthermal-radial-support-2026-11-29.json).

## Collision-quadrature sensitivity with fixed caps

Hold q=64, the 512 × 32 numerical history, the occupation reconstruction,
the same free background, and both integration caps fixed. Raise the
pair orders (invariant mass, boost and decay angle) from (21,52,40)
to (25,60,48); separately raise the elastic quadrature order from 28
to 36. Then repeat with both higher orders. These are two-level
contrasts, not an asymptotic convergence or error bound.

Relative to the absolute baseline warm correction, the pair-only,
elastic-only, and joint changes are respectively -0.00768%, +0.01678%,
and +0.01502%. The joint change of the **finite warm increment itself**
is +4.54e-8 relative to that increment; the frozen warm increment changes
by +1.22e-9 relative. The mixed difference, joint minus the two
single changes, is +0.00592% of the small correction. Adding the
single changes is therefore not exact for the evolved feedback response.
The combined warm correction is -2.9400971e-4 relative to the linear
warm increment. The worst number-ledger discrepancy is below 1.6e-13
of the integrated number increment; both pressure-work residuals
remain below 2.11e-5 of transferred heat. This does not vary the
independent collision caps, scalar treatment, or physical model.

~~~sh
for mode in '' '--pair-refine' '--elastic-refine' '--pair-refine --elastic-refine'; do
  python -W error kinetics/fd_portal_finite_nonthermal_bath.py "$EOS_FILE" \
    kinetics/results/fd-portal-post-transition-direct-2026-11-29.json \
    --n 512 --segments 32 --fine --rate-one $mode
done
python -W error -m unittest -v test_fd_portal_nonthermal_kernel_quadrature
~~~
[Independent and combined kernel contrasts](results/fd-portal-nonthermal-kernel-quadrature-2026-11-29.json).
