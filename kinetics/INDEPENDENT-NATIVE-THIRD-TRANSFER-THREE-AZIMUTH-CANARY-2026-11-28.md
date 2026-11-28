# Independent third-chart transfer azimuth canaries

The original third chart has 336 complete coarse geometry rows on
[0.0015,0.004], with 223 before and 113 after the charged-energy crossing.
The coarse archive is preserved byte for byte but has **no paired
third-chart transfer mesh** in this result. Choose one fixed midpoint
on each sign from the largest absolute coarse gross inverse charged
contribution: panels 3 and 329. This selection is independent of the
earlier fine-chart drift-based probes.

The frozen third pole has w = 0.002305223782122649 and scalar mass
0.0008672414471781534. The daughter mass and rational outward pole box
satisfy the same exact quadratic transverse propagator criterion as
the fine calculation. The outward analytical bound for the relative
azimuth truncation at output rule 34 is 3.357 × 10⁻⁸ for nonnegative
contributions in exact arithmetic. Raw canary JSON stores a nearest
decimal for reference; the combined checked receipt rounds up.

Compare the independent full 34-point reflected stock spin sum to the
three-heavy-evaluation candidate on both frozen midpoints. Maximum gross
relative differences are 1.90 × 10⁻¹⁶ (panel 3) and 2.87 × 10⁻¹⁵
(panel 329), with the same fixed-q support. This is a
local arithmetic canary and not a third full q integral, numerical
fine-versus-third rate comparison, stock refinement, or physical claim.
The separate ongoing third past bridge covers a different aperture and
has not been changed.

From kinetics/:

    export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
    python -W error finite_mass_qed_native_third_transfer_azimuth_canary.py results/third-transfer-bridge-0.jsonl.gz 3
    python -W error finite_mass_qed_native_third_transfer_azimuth_canary.py results/third-transfer-bridge-0.jsonl.gz 329
    python -W error finite_mass_qed_native_third_transfer_azimuth_receipt.py results/third-transfer-bridge-0.jsonl.gz results
    python -W error -m unittest test_finite_mass_qed_native_third_transfer_azimuth_receipt
