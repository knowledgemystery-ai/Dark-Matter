# Integrated pre-crossing control and signed azimuth budget on two panels

The original two midpoint probes had different kinematic transfer signs.
The same frozen pre-crossing panel 2 is now integrated on the exact
interval [0.0016314750444362837,0.0017038809443140233].
With q4/cos8/radial8 fixed, azimuth order 34 rather than 18 changes
the relative inverse charged energy by −3.484099 × 10⁻⁸.
At fixed azimuth 34, changing q4 to q6 gives a maximum observed
componentwise relative drift of 3.671 × 10⁻¹². For the distinct
post-crossing panel 227 the corresponding values were
+7.649366 × 10⁻⁶ and 1.821 × 10⁻¹⁰. Neither diagnostic bounds
continuum scalar-q error.

## Signed propagation

At the fixed outer rule, each forward/inverse channel integrated with
the absolute kinematic transfer weight is nonnegative. Build four
such positive terms (forward and inverse, separately for each panel)
and check their reconstruction against the separately centered
charged-energy ledgers. If the positive azimuth-only relative bound is
e, each observed magnitude x lies against an exact azimuth mean in
[x/(1+e), x/(1−e)]. Add or subtract the endpoints using the known
kinematic and reaction signs. If cancellation makes the interval
contain zero, no relative signed guarantee or sign is returned.
This step uses rational arithmetic for interval propagation and
widens the displayed decimal endpoints.

On both q rules the two isolated net coefficients retain opposite
signs against **azimuth truncation alone**: positive in panel 2 and
negative in panel 227. Upper relative azimuth budgets for their nets
are 7.155 × 10⁻⁶ and 5.963 × 10⁻⁶ respectively. As a cancellation
illustration on this two-panel selection only, adding the signed
inverse terms needs a looser budget below 1.2 × 10⁻⁵. The two panels
are disjoint and not an approximation to the entire bridge. Neither
the sign nor the budget is a statement about the full transfer,
floating error, other q/cosine/energy discretization, or a physical
bath evolution. The unchanged full independent mesh still must pass.

Replay from kinetics/ using the archived JSONs:

    export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
    python -W error finite_mass_qed_native_transfer_high_azimuth_past_panel.py results 4
    python -W error finite_mass_qed_native_transfer_high_azimuth_past_panel.py results 6
    python -W error finite_mass_qed_native_transfer_high_azimuth_past_receipt.py results results/transfer-p2-az34-q{4,6}-2026-11-28.json
    python -W error finite_mass_qed_native_transfer_two_panel_signed_budget.py results 4 results/transfer-p{2,227}-az34-q4-2026-11-28.json
    python -W error finite_mass_qed_native_transfer_two_panel_signed_budget.py results 6 results/transfer-p{2,227}-az34-q6-2026-11-28.json
    python -W error -m unittest test_finite_mass_qed_native_transfer_azimuth_signed_budget test_finite_mass_qed_native_transfer_two_panel_signed_budget
