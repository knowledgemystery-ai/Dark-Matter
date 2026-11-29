# Evolve the finite pair-plus-elastic feedback on a prescribed late chart

Use the vacuum charged-lepton pair and elastic kernels from the
[direct mixed tangent](FD_PORTAL_PAIR_ELASTIC_MIXED_TANGENT.md), with
the same pinned restart at 47.67 MeV and endpoint 10.70 MeV. The
visible temperature law, Hubble rate and bath thermodynamics are
prescribed and do not evolve with the dark occupation.

Interpolate the pair incidence matrices convexly. For elastic
scattering, interpolate the total symmetric mobility logarithmically
and its normalized shape convexly, then restore the Boltzmann ratio
with the visible temperature and pivot energies at the actual time.
See [midpoint validation](FD_PORTAL_ELASTIC_MOBILITY_TIME.md). The
method preserves elastic detailed balance at intermediate times;
this section does not claim exact pair detailed balance on these
interpolated receiving pivots.

The frozen baseline, linear history, analytic occupation Jacobian
history and finite rate-multiplied histories all use the same
interpolants. The finite source as a function of the occupation is
an exact quadratic polynomial, but its time dependence is not
polynomial. Integrate the signed perturbation directly, and compare
an adaptive DOP853 solve with nonautonomous SSPRK(3,3). In the
latter, bound each forward Euler step by the positive total gain
and loss coefficients per cell to keep every evaluated occupation
in [0,1]. Compare each method's finite-minus-linear result against
its own linear history, so a small time-step error in the much
larger baseline is not mistaken for physical feedback.

At 512 radial intervals and 128 time anchors, the physical-rate
feedback is -2.8353e-5 in total number, -7.5461e-5 in endpoint
kinetic energy and -2.0168e-4 in smooth q>32 endpoint kinetic
energy, each relative to its matched combined linear increment.
The finite difference increases by 3.9979–4.0065 times each time
the common rate multiplier doubles from 1 through 8. This is a
rate multiplier, not the microscopic amplitude. The finest SSP
and DOP calculations agree within 1.4e-7 relative to the small
finite differences. The elastic equilibrium residual and
elastic count defect remain below 5e-16 and 1.1e-16 of gross
activity, respectively, in the finest run. The summed
elastic affinity and independent cell ledgers agree to
roundoff with nonnegative event entropy in the reconstructed mode.

In absolute units, the three sampled leading tangent moments
agree with the independent original-event mixed receipt to
0.11% relative to the small tangent. The unmatched linear
comparison still differs by about 2.02e-4 in the warm band.
The agreement of paired differences and of the direct tangent
does not turn the unmatched baseline discrepancy into a physical
shift.

The paired corrections are ratios of the linear increment, not a
change in total abundance. Compare normalized and absolute tangent
errors separately. A trajectory on this fixed chart, even with
finite Fermi feedback, is not a fully thermodynamic expanding
solution, a relic spectrum, or an input to CLASS.

Reproduce with pinned normalised EOS:
~~~sh
export PYTHONPATH=kinetics OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python -W error -m unittest -v test_fd_portal_time_balanced_pair_elastic
python -W error kinetics/fd_portal_time_balanced_pair_elastic.py "$EOS_FILE" \
  kinetics/results/fd-portal-post-transition-direct-2026-11-29.json \
  kinetics/results/fd-portal-pair-elastic-mixed-tangent-2026-11-29.json \
  --radial 512 --segments 128 --order 28 --cut 42
~~~
[Finite rates, tangent, and refinement cases](results/fd-portal-time-balanced-pair-elastic-2026-11-29.json).
