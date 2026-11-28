# Minimum neighboring variation at a specified finite clock budget

Keep the last archived eight-control tangent calculation and its two
independent matrix integrations. This inverts the previous set of
discrete variation experiments: choose the smallest cap V on adjacent
control differences, subject to a total clock area ceiling equal to
1.0001 times the archived unrestricted feasible **upper** cost for
that integration setting. The use of that specific bound, rather
than an unnamed theoretical minimum, is part of the problem.

Let z_i be the eight suppressions between 0 and 1, and L the sum of
interval widths. Write c_i = Δ_i/L, and let A z be the vector of each
successive difference and its negative. For each adjacent comparison
let P_i = (Δ_i+Δ_(i+1))/(2L) (repeated for the other sign), so the
constraint is A z ≤ P V. The area limit is cᵀz≤τ. The old strict feasible
witness has V below 100 and respects this cost ceiling, so restricting
the search to V∈[0,100] cannot remove a minimum.

As before, for any frozen carried direction the full matrix condition
implies a necessary inequality G z ≥ b. For nonnegative multipliers
λ, μ and ν of the directional, variation and budget constraints,
respectively, a lower bound on V over the unit box is

    λ·b − ντ − sum(max(λG − μA − νc, 0)) − 100 max(μ·P − 1, 0).

Derive it by taking the appropriate box support of z and V after
combining those exact constraints. Floating linear programming only
selects directions and a trial control. Rebuild every directional
coefficient and this weak lower bound in exact rationals on the
binary integrated matrices. Test upper feasibility by exact cost,
differences and a strictly negative two-by-two Sylvester certificate.
Convex mixing toward the original strict low-area witness is allowed
only within the same cost ceiling. No continuum matrix integration
accuracy, arbitrary waveform optimum, different EOS, or physical
stability is claimed.

From kinetics/ with the original archived EOS table:

    export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
    python -W error -m unittest test_fd_portal_entropy_minimum_slew_certificate
    python -W error fd_portal_entropy_minimum_slew_budget.py "$EOS" results

## Verified finite inversion

The two observed numerical settings put the minimum cap in
[11.2027304533, 11.2031599377] and
[11.2027304248, 11.2031599092], respectively (rounded outwards in
this display). Their strict cost ceilings are approximately
1.548508388 × 10⁻⁵ and 1.548508383 × 10⁻⁵ in the same clock units.
This permits about 59% less adjacent variation than the old
unrestricted feasible witness, whose observed cap is 27.2691491.
That comparison is to the particular archived witness, not a
least-variation claim about every freely segmented optimum.
The floating search includes a small interior pad; it is not added
to the exact weak-dual constraints used to report the lower bound.

The archived binary normalized matrices can replay the rational
certificate without reintegrating the trajectory:

    python -W error -m unittest test_fd_portal_entropy_minimum_slew_certificate test_fd_portal_entropy_minimum_slew_budget

To regenerate both the matrices and the result, pass a new
--matrix-output path to fd_portal_entropy_minimum_slew_budget.py
and compare the two output byte streams against the committed JSON.
