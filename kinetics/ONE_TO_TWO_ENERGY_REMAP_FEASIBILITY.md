# Can the original receiving stencil match both moments?

Revisit the [saved wrong-energy source](ONE_TO_TWO_PARTIAL_BURST_FIXED_BATH.md) without changing any occupation, grid, accepted event, or total forward and reverse event count. Treat the two nonnegative directions separately. For one event of physical parent energy E, the possible moment per unit count is the convex hull of its originally positive receiving-pair energies. If it contains E, mix the original distribution toward the nearer correcting extreme while preserving individual-event count and keeping all originally forbidden pairs zero. Otherwise no redistribution within that allowed support can do this. Keep the original rates on any such infeasible event and account for its residual separately.

All active gross directions on the 30 saved initial and 30 saved terminal states had a feasible remap. On these traces, the largest corrected absolute energy discrepancy is 1.66 × 10⁻¹⁵ of the original gross event-energy scale; on the finest stimulated ξ=0.99 terminal state, it falls from about 3.69% to 4.42 × 10⁻¹⁷. The proof is not universal: a simple regression with only one allowed pair and a different physical event energy forces an infeasible direction. A saved-state remap does not show that a new time integration will preserve bounds at all intermediate states, maintain equilibrium or reproduce the corrected spectrum. It is a feasibility control, not a replacement for the original operator.

From `kinetics/`:

    d=2026-11-28
    python -W error one_to_two_energy_remap_feasibility.py \
      "results/fixed-bath-partial-burst-traces-$d" \
      "results/one-to-two-partial-burst-fixed-bath-$d.json.gz" |
      cmp - "results/one-to-two-energy-remap-feasibility-$d.json"
    python -W error -m unittest test_one_to_two_energy_remap_feasibility
