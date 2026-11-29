# Separate exact equilibrium damping structure from the smallest numerical rates

For this held common-temperature Fermi reference, use both the
[balanced elastic projection](FD_PORTAL_BALANCED_ELASTIC_INCIDENCE.md)
and the [balanced pair projection](FD_PORTAL_BALANCED_PAIR_INCIDENCE.md).
This is a held equilibrium diagnostic, not the freely redshifted
nonequilibrium spectrum or the linearized expanding trajectory.

A small log-odds perturbation z has occupation perturbation
f(1-f)z. The thermal elastic directional flux W is symmetric;
the pair forward and reverse flux P is the same symmetric matrix.
The extensive elastic Jacobian is minus diag(row sums of W) plus W,
whereas the pair Jacobian is minus diag(row sums of P) minus P.
The corresponding damping quadratic forms are half the sums of
W times the squared difference of the two z values and P times
their squared sum, respectively. The graph form is checked against
direct differentiation of the two independent occupation operators.
For rates, use the symmetric normalization by the square root of
the actual phase-volume weight V f(1-f); units are per log scale factor.

Across three temperatures, three radial resolutions and two event
quadratures, the elastic receiving graph stays connected, and the
uniform chemical-affinity direction has zero elastic damping.
The pair operator removes that null direction; on every tested
mesh every pivot has a positive same-pivot pair weight. The
paired graph forms show nonnegative damping and match direct
operator derivatives to roundoff for uniform, energy, warm,
and oscillatory perturbations.

The smallest positive rates themselves are not converged. For
example, at the held 10.70 MeV endpoint, changing event order at
128 intervals moves the smallest combined positive rate from
1.23e-7 to 2.69e-6; subsequently increasing to 256 intervals
gives 9.51e-7. The finest elastic nonzero rate there is 9.80e-11.
The exact null and sign structure do not validate a minimum
physical equilibration rate or a cosmological freeze-out
claim. Cutoff, grid, and event-rule sensitivity remain explicit.

Reproduce with the pinned normalised EOS:
~~~sh
export PYTHONPATH=kinetics OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python -W error -m unittest -v test_fd_portal_balanced_collision_graph
python -W error kinetics/fd_portal_balanced_collision_graph.py "$EOS_FILE" \
  kinetics/results/fd-portal-post-transition-direct-2026-11-29.json --n 256 --fine
~~~
[Held damping and sensitivity data](results/fd-portal-balanced-collision-graph-2026-11-29.json).
