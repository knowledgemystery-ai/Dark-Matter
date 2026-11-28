# First complete stock-to-candidate panel comparisons

The first two **complete** dense stock panels were checked against the
independent quadratic azimuth candidate, on the original native fine
chart and exact panel boundaries. Scalar q, angular cosine, and charged
radial orders are fixed at 6,12,12. The stock full azimuth rule is 24;
the candidate uses three heavy evaluations and outputs azimuth order 34.

| Exact panel (zero-based) | Maximum scaled number/scalar/centered difference | Maximum scaled charged difference |
|---|---:|---:|
| 0 | 3.788 × 10⁻¹¹ | 3.757 × 10⁻¹¹ |
| 1 | 6.398 × 10⁻¹¹ | 6.353 × 10⁻¹¹ |

These are local paired differences for fully completed panels, not a
prefix estimate or an error bound for any missing panels. Raw original
mesh rows and separately tagged candidate receipts are archived byte for
byte. The first whole-panel comparison includes the effect of changing
both the evaluator and azimuth 24→34.

After these checks, start two disjoint-shard candidate integrations on
the unchanged 234-panel topology, with outer rules (4,8,8) and (6,12,12)
and the same output azimuth 34. The frozen stock calculation continues
unchanged. Neither candidate arm is admitted by this seed. Check all
234 rows per arm, separate charged signs as well as total moments, and
retain a record if any original tolerance is breached.

From kinetics/:

    python -W error finite_mass_qed_native_transfer_three_azimuth_candidate_panel_compare.py results results/native-transfer-three-azimuth-seed/stock-mesh2-panels-000-001.jsonl results/native-transfer-three-azimuth-seed 0 1
    python -W error -m unittest test_finite_mass_qed_native_transfer_three_azimuth_stock_seed
