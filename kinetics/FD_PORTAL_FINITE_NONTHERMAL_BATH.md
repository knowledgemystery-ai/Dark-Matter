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
