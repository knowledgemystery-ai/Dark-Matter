# Preserve exact Fermi equilibrium in the elastic momentum projection

The held vacuum charged-lepton elastic operator obeys detailed
balance at the prescribed visible temperature. The direct integral
uses the original event energies; ordinary positive projection of
the directed event weights need not keep balance at the new pivots.
Count conservation alone does not detect the resulting spurious
motion within the momentum distribution.

For an unordered elastic event at original dark energies a and b,
remove the visible Boltzmann ratio by taking the geometric mean of
the two positive directed weights. Project this symmetric mobility
onto the two pairs of neighbouring pivots with nonnegative
products of the barycentric weights. Restore the visible factor
exp((E_i-E_j)/(2T)) at the receiving pivots E_i,E_j. This makes
the ratio of the restored directed weights exp((E_i-E_j)/T).
Multiplication by f_i(1-f_j) then gives a symmetric pair flux at
the equilibrium Fermi occupation for **any** dark chemical potential.
The symmetric mobility is an alternate quadrature, not an extra
adjustable fit parameter.

At three held temperatures and three chemical potentials, the
balanced source at equilibrium is zero to less than 5e-16 in
L1 norm relative to gross elastic activity. With ordinary projection,
at 512 intervals the same quantity is 0.26% to 0.47% across the
two angular rules and held states. A positive occupation constructed
by tilting the equilibrium log odds by at most 1e-5 can even give
negative discrete entropy production under the ordinary projection.
On the identical state, the balanced projection gives positive
entropy. This tilt is an adversarial numerical test, not a physical
initial condition.

For the original freely redshifted off-equilibrium occupation
and the finer event rule, 512 intervals give 0.0369%–0.0475%
relative error in the smooth q>32 elastic endpoint-kinetic source
with ordinary projection and 0.0106%–0.0124% with the balanced
projection. Thus exact balance here does not come at the cost of
a larger error in that particular tail measure. Neither property
establishes a full evolving spectrum. The observation is limited
to these held vacuum elastic states and the tested grid family.

The entropy proof is local: if a_i is the dark log odds plus E_i/T,
the affinity between two cells is a_i-a_j. Each pair contributes
half the product of its antisymmetric flux and affinity, which
is nonnegative when detailed balance holds. An independently
summed cell entropy ledger agrees with the pair ledger, and
the total dark number source remains zero.

Reproduce from the PR checkout using the pinned normalised EOS:
~~~sh
export PYTHONPATH=kinetics OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python -W error -m unittest -v test_fd_portal_balanced_elastic_incidence
python -W error kinetics/fd_portal_balanced_elastic_probe.py "$EOS_FILE" \
  kinetics/results/fd-portal-post-transition-direct-2026-11-29.json \
  --order 28 --cut 42
~~~

[Raw held-state and refinement receipt](results/fd-portal-balanced-elastic-incidence-2026-11-29.json).
