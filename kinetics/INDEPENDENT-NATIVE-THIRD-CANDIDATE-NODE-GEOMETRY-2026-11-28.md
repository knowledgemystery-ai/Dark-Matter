# Check every proposed third-chart scalar node before any integral

This is a geometry-only test and a guarded **prospective** runner,
not a third-chart paired result. The source is the exact 336-row
native third coarse geometry already archived. No spin sums were
evaluated. Keep the distinct four pointwise controls (representative
points 3/329 and near-cut neighbors 222/223) and the verified
four-way balanced geometry plan fixed.

Under the proposed scalar orders 4 and 6, check all 1,344 and
2,016 Gauss nodes. Each lies inside its exact panel and original
scalar histogram cell. The negative/positive binary kinematic sign
counts are 892/452 and 1,338/678. The closest positive node in the
order-6 rule is panel 223, node 0, with |E−w| ≈ 2.445 × 10⁻¹¹.
All signs agree with naive subtraction on this tested set, but its
relative discrepancy can reach 5.468 × 10⁻⁹ on the positive side.
A stable rational-numerator implementation is used in the
prospective independent charge energy sum; it is still checked
against the ordinary three-moment ledger.

The candidate gate cannot launch a full third integration from a
geometry receipt. It requires a genuinely accepted, independently
replayed complete native fine pair and its future exact archives,
including agreement of the separate charge signs. No such third
launch is claimed here. The existing third past and original fine
stock calculations are untouched.

From kinetics/:

    export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
    python -W error finite_mass_qed_native_third_candidate_geometry_receipt.py results |
      cmp - results/native-third-transfer-candidate-node-geometry-2026-11-28.json
    python -W error -m unittest test_finite_mass_qed_native_third_candidate_geometry_receipt test_finite_mass_qed_native_third_candidate_admission
