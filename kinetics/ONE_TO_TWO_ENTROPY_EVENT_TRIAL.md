# An event-rate alternative that passes discrete thermal and boundary tests

The [saved-state remap](ONE_TO_TWO_ENERGY_REMAP_FEASIBILITY.md) fixes the discrete deposited energy on its feasible states, but keeps every original event's total forward and reverse rate. It cannot correct a pre-existing thermal reaction residual. At common temperature and with occupations evaluated at the receiving mean energies, the original operator's worst per-event thermal residual divided by its own gross forward-plus-reverse rates is 0.2504 on the finest original grid (including small-rate events). Redistributing the original rates without changing their sums does not alter that diagnostic. This is not a 25% total-abundance or energy error.

The independent trial interpolates two **quantum odds** rather than daughter occupation: log(fχ/(1−fχ)) for the fermion and log(1+1/fφ) for the boson. Thermal values are linear in the receiving mean energy. At each physical event, both interpolants therefore recover the thermal occupations to floating-point accuracy. Evaluate one common quantum rate there and distribute it with the original barycentric weights: the exact event energy and two daughter counts are then reproduced by construction. An active empty boson bin sets its interpolant to zero. An active empty or full fermion bin imposes its one-sided value; a stencil mixing exactly empty and exactly full fermion bins carries zero rate. That last closure preserves bounds but can suppress transfer artificially and requires separate tests in live evolution.

The thermal event residual is below 3 × 10⁻¹⁵ on all three original grids. Independent finite boundary tests simultaneously check the signs of the derivatives at empty/full bins, inactive zero weights, paired number and deposited energy. This establishes the static/common-state algebra only. The trial is isolated from the original operator, is not a production replacement, and does not establish a converged or physical burst. Short and long dynamic evolution require separate controls.

From `kinetics/`:

    d=2026-11-28
    python -W error one_to_two_entropy_event_equilibrium_compare.py |
      cmp - "results/one-to-two-entropy-event-equilibrium-$d.json"
    python -W error -m unittest test_one_to_two_entropy_event_trial
