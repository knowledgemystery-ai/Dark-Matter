# Uniform exact margin envelope for the frozen finite clock problem

Keep the previous two held normalized 2 by 2 matrices, eight controls
and common fixed clock ceiling 1.5485083831599013e-5. The goal is to enclose
the best **common-vector** additive contraction margin at every cap
between 11.21 and 16, without using an empirical fitted curve.

Between any two certified numerical caps, interpolate their feasible
control vectors and margins with the same rational coefficients. The
box and area constraints are convex, each signed adjacent difference
is affine in the controls and cap, and the two strict Sylvester
negative-definiteness certificates imply the same strictly negative
matrix property for any such interpolation. The interpolated margin
is therefore an exact piecewise affine lower bound.

For each solved cap, retain the nonnegative weak-dual multipliers
from the finite directional constraints and all normalized adjacent
variation and area inequalities. The same multipliers are valid at
every cap: the adjacent bound appears only on their right-hand side.
Hence each set of multipliers gives an exact affine upper bound
across the full domain. Use their pointwise minimum. Enumerating all
potential rational pair intersections between upper lines and all
lower knots gives the maximum width, not just a sampled error.

The four published cases reproduce unchanged. Three additional knots
suffice. The maximum width anywhere across the whole cap interval is
about 5.11629e-12 in the normalized additive margin. For example,
at cap 13.5 the bracket is approximately
[9.0398914259e-7, 9.0399425635e-7]. The archive contains the rational
primal and directional dual data, and an independent test rebuilds
their validity and the exact width using active-interval intersections
instead of enumerating every crossing.

This is a uniform parameter result for the fixed finite two-matrix
problem, explicitly not a numerical-continuum/time integrator bound,
a statement about an arbitrary control waveform, or a physical EOS
or evolution result. Outside the stated cap interval, this two-sided
archive does not give a bracket.

From kinetics/ with the previously admitted input files:

    export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
    python -W error fd_portal_entropy_held_cap_envelope.py results |
      cmp - results/fd-portal-entropy-held-cap-envelope-2026-11-28.json
    python -W error fd_portal_entropy_held_cap_envelope.py results --cap 13.5
    python -W error -m unittest test_fd_portal_entropy_held_cap_envelope
