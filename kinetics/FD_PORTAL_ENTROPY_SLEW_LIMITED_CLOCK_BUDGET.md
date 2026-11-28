# Finite adjacent-variation budgets for the same carried FD tangent

Keep the same eight expansion-clock intervals used in the previous
unrestricted held-tangent problem, the same paired integrations, and
the same frozen temperature table. Every suppression d_i stays between
0 and 1. A new finite constraint compares neighboring coefficients.
If ell_i are positive interval lengths, with total whole-window
length L, require
|d_(i+1) − d_i| ≤ V (ell_i + ell_(i+1))/(2L).
Here V is a dimensionless maximum adjacent difference per unit
normalized midpoint clock. This limits differences between piecewise
constant controls; it does not make a continuous or differentiable
physical waveform. V=0 recovers a common uniform suppression.

For the two-dimensional carried space let H be the strictly contracting
reference and R_i the positive excess rate integrated on interval i.
A candidate is feasible if the complete symmetric form
H + sum_i(1−d_i)R_i is negative semidefinite; the stored upper certificate
is strictly negative definite. The cost is sum_i(ell_i d_i). Each
explicit carried direction gives a necessary linear inequality.
Additionally encode the two signs of each neighboring constraint.
Nonnegative multipliers of these inequalities give a weak lower
bound after taking the extrema on the unit control box. The method
does not need to believe the floating LP solver's returned objective.

For the reported interval, recompute every direction's necessary
quadratic coefficient and the weak dual bound in exact rational
arithmetic on the binary64 integrated matrices. The feasible upper
cost is also rational; check the actual two-by-two negative definite
condition by its first diagonal and determinant and check all slew
bounds exactly before rounding display endpoints outwards. Floating
search only supplies the directions and candidate, and two previously
validated numerical settings are kept separate. Exact algebra on the
stored matrix entries does not certify their continuum integration error.

Scope: one numerically held trajectory, fixed tangent and rate split.
No different EOS, arbitrary waveform optimum, evolving two-bath
stability, or observational consequence is inferred.

From kinetics/ and the same frozen EOS table as the prior eight-clock
result:

    export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
    python -W error -m unittest test_fd_portal_entropy_slew_clock_certificate
    python -W error fd_portal_entropy_slew_limited_exact_clock_budget.py "$EOS" results

## Verified finite costs

| Neighbor cap V | Approximate minimum clock area | Excess versus freely segmented optimum |
|---:|---:|---:|
| 0 (uniform) | 1.60347269 × 10⁻⁵ | 3.55986% |
| 0.25 | 1.55155982 × 10⁻⁵ | 0.20708% |
| 1 | 1.55006032 × 10⁻⁵ | 0.11023% |
| 4 | 1.54960399 × 10⁻⁵ | 0.08076% |
| 16 | 1.54845637 × 10⁻⁵ | 0.00665% |

Both observed numerical settings resolve the same ordering. Even V=0.25
recovers about 94.18% of the area reduction from the uniform control
to the previously unconstrained eight-segment solution. Any reported
area interval has width below 6.588 × 10⁻¹⁴ in clock units when treating
its already integrated binary matrix entries as exact. The full
JSON keeps each cap and each integration setting separate.

The exact finite problem is convex in (V,d): convex combinations of
two feasible controls remain feasible at their corresponding averaged
caps. This gives usable interpolated upper costs between sampled caps,
not a new lower bound from linear interpolation or from choosing a
continuously varying thermal equation of state.
