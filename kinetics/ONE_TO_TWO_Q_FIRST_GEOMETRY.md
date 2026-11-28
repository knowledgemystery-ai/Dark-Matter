# Static admission of a separate positive q/E event geometry

Build a direct product of Gauss rules in the [exact q-first support](ONE_TO_TWO_Q_FIRST_FROZEN_SEED.md), not an extrapolation from the original angles. Split the outer scalar momentum at the original receiving mean energies and certain diagnostic q cuts. For each scalar node, split the inner mother energy at q plus the original fermion receiving mean energies. The Jacobian gives positive weights 4M dq dE/(2π²). Keep the same receiving shell geometry, exact pair energies, Pauli capacities and common odds event operator.

On the original 180-shell receiving chart, orders 1, 2 and 3 have respectively 11,328, 45,598 and 102,363 positive event samples. For an exact continuous fermion seed at ξ=.99, the positive spontaneous source below q=.001 differs from independent nested continuous quadrature by about −0.5765%, −4.55 × 10⁻⁶ and −2.40 × 10⁻⁹ respectively (last two values are relative fractions). This checks a positive startup moment, not early or late burst accuracy. Independent exact-on-shell common-temperature, paired number/energy, empty-boson and Pauli-boundary tests all pass on the three static geometries. No time evolution or replacement of the original operator is included in this artifact.

From `kinetics/`:

    d=2026-11-28
    for n in 1 2 3; do
      python -W error one_to_two_q_first_geometry_fixture.py "$n" |
        cmp - "results/q-first-geometry-g2-order$n-$d.json"
    done
    python -W error -m unittest test_one_to_two_q_first_geometry_fixture
