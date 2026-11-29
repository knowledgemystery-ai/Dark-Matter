# Check the bath-only correction with a finite evolution

Take the free dark background and same late vacuum portal. Evolve
the spectator-visible entropy using the opposite of the local dark
deposited energy, and use full EOS inversion for the visible
temperature. Recompute H from the actual visible density, free
dark baseline and accumulated dark density increment. Evaluate the
event kernels with the actual temperature and H, while deliberately
keeping the dark collision occupation on the freely redshifted
reference. This isolates the finite bath and expansion effect from
the nonlinear Pauli response.

The projected dark energy in each update is injected with the
opposite sign into the visible entropy equation. For an independent
integrated test, separately integrate the visible-pressure difference
and the redshift pressure work of the dark occupation increment.
A matched run with the same SSPRK(3,3) time points but fixed
temperature and H supplies the linear reference. Subtract it before
dividing by the rate multiplier squared, and normalize by the
unscaled linear rate-one increment. The rate multiplier is not the
microscopic interaction amplitude.

At 512 radial intervals and 32 panels, finite bath-only
warm-kinetic feedback is -9.22458e-5 of the matched linear result.
The corresponding number and total endpoint-kinetic terms are
-5.07939e-5 and -5.75267e-5. Doubling and quadrupling the rate scale
changes the divided warm correction by less than 0.025% of its
size. The independent [bath tangent on the coherent free chart](FD_PORTAL_COHERENT_SECOND_ORDER.md)
has the same sign and agrees to about 0.15% in this warm measure.
The cumulative dark and visible work residuals at the endpoint
are below 2.11e-5 relative to the transferred heat at fine resolution,
versus about 2e-4 at 16 panels. This verifies a finite diagnostic
with frozen collision factors, not a self-consistent nonthermal
thermal history.

Reproduce with pinned normalised EOS:
~~~sh
export PYTHONPATH=kinetics OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python -W error -m unittest -v test_fd_portal_finite_frozen_bath
python -W error kinetics/fd_portal_finite_frozen_bath.py "$EOS_FILE" \
  kinetics/results/fd-portal-post-transition-direct-2026-11-29.json --n 512 --segments 32 --fine
~~~
[Finite response and pressure-work checks](results/fd-portal-finite-frozen-bath-2026-11-29.json).
