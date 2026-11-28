# Two complete fine native N34 transfer ledgers pass the original gate

The candidate compares two dedicated 234-panel meshes on the same
native fine fixed pole and q=[0.0015,0.004]. The real transverse
numerator is sampled at three azimuth positions to reconstruct its
quadratic coefficient; its rational denominator uses the same
effective azimuth order 34 in both meshes. Every original name,
source hash, coefficient hash and exact panel interval is preserved.
The candidate does not replace or modify the independent stock run.

| Observed paired check | Maximum relative discrepancy |
|---|---:|
| Number, scalar energy, centered scalar energy | 2.91049e-11 |
| Separately formed total charged energy | 2.50336e-11 |
| Independently summed charged-energy sign groups (154 and 80 panels) | 2.47618e-11 |

The frozen acceptance limit is 3e-5 for each comparison. The original
files and restored archives produce exactly the same acceptance JSON.
The separately checked join now combines four exact neighboring
fixed-pole pieces on [1e-6,0.015] for **this fine chart only**. The
charged sign partitions in the transfer segment are not discarded.
The angle-only alias budget at the one test held occupation 1e-8
is separate; it is not a bound for all the other numerical coordinates.

This acceptance is not spatial convergence, coverage of all q,
a continuum error estimate, an inferred population, or a result
for the separate third chart. That chart requires an independent
complete tagged experiment with its own coverage and checks.

Rebuild the exact raw candidate tar members before using the existing
receipt. The archive SHA256 values, by mesh, are
19cac2721a58c2649a9af23b2690795ff7ce2bb5ce697f4543bb1ce4bdfd6f67
and 190421acf926388dbbdbfe1ed05689ca9f40df8d94b150f1399f9b407d4bb66f.

    export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
    d=2026-11-28; p=$(mktemp -d)
    for i in 1 2; do
      f="fine-native-three-node-az34-mesh$i-$d.tar.gz"
      cat "results/$f.part."* > "$p/$f"
    done
    gzip -dc "results/fine-native-three-node-az34-complete-pair-$d.json.gz" > "$p/pair.json"
    python -W error finite_mass_qed_native_transfer_three_azimuth_full_receipt.py compare \
      results results "$p"/fine-native-three-node-az34-mesh{1,2}-$d.tar.gz |
      cmp - "$p/pair.json"
    python -W error finite_mass_qed_native_transfer_fine_candidate_join.py \
      results results "$p/pair.json" "$p"/fine-native-three-node-az34-mesh{1,2}-$d.tar.gz |
      cmp - "results/fine-native-three-node-az34-joined-$d.json"
    python -W error finite_mass_qed_native_transfer_candidate_azimuth_budget.py \
      results results "$p/pair.json" 1e-8 "$p"/fine-native-three-node-az34-mesh{1,2}-$d.tar.gz |
      cmp - "results/fine-native-three-node-az34-angle-budget-$d.json"
