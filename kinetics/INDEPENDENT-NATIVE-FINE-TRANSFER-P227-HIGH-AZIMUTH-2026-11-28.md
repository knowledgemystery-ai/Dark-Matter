# One integrated late transfer panel: separate azimuth from scalar q

The earlier midpoint probe selected panel 227 as the largest absolute
inverse charged difference after the transfer crossing. This follow-up
integrates the whole exact panel q=[0.0034139504806878027,
0.0035792827463985797]. It does not alter the native fine full bridge.

First hold the original medium order (q, cosine, radial energy)=(4,8,8)
and raise only full azimuth order from 18 to 34. The signed charged
inverse coefficient changes by +7.649366 × 10⁻⁶ in relative
symmetric normalization; it is negative on this transfer side, so
its magnitude falls. Then hold (cosine, radial energy, azimuth)=(8,8,34)
and raise q from 4 to 6. The maximum relative change over the nine
number/scalar/centered terms and three charged terms is
1.820103 × 10⁻¹⁰. The changed q rules use six and four independently
evaluated nodes with identical pole, scalar histogram bin, and panel
edges. Both exact node ledgers are archived.

This agrees with the earlier azimuth diagnosis on the full selected
panel. It **does not** establish a bound on scalar-q error in this panel
or the other 233 panels, a whole-bridge rate, a third-grid result, or a
physical energy-transfer prediction. The independent full mesh
refinement continues unchanged. Its gate remains 3 × 10⁻⁵.

From kinetics/ run:

    python -W error finite_mass_qed_native_transfer_high_azimuth_panel.py results 4
    python -W error finite_mass_qed_native_transfer_high_azimuth_panel.py results 6
    python -W error finite_mass_qed_native_transfer_high_azimuth_receipt.py results \
      results/transfer-p227-az34-q{4,6}-2026-11-28.json
    python -W error -m unittest test_finite_mass_qed_native_transfer_high_azimuth_receipt
