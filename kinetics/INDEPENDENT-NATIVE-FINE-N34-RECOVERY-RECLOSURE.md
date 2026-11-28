# Independent reclosure of the published fine N34 pair after workspace recovery

Reassemble the two published tar archives using the [exact archive instructions](INDEPENDENT-NATIVE-FINE-THREE-AZIMUTH-COMPLETE-2026-11-28.md). Recheck every raw member name and original record hash, match both outer geometries and six exact controls against the published planner, and match the 234 original panel intervals. Recompute affine and centered-energy closures and the separate charged pieces from the original fixed pole and scalar mass. Both aggregate arrays and all three recorded paired drifts reproduce exactly, including the 154/80 charged sign partition. The unchanged acceptance threshold is 3 × 10⁻⁵; all three reproduced maxima are below 3 × 10⁻¹¹. This confirms a result already archived, not new fine or third physics.

**Recovery limitation:** the original historical imports `finite_mass_qed_native_transfer_fine_candidate_join.py` and `finite_mass_qed_native_transfer_three_azimuth_full_receipt.py` were not present in the recovered archive or the pinned PR tree. This independent reclosure does not impersonate those modules, waive their admission contract, or start the third worker. Recover the exact original imports or explicitly review a fully specified alternative admission path before processing the separate third pair. No missing partial prefix is imputed.

From `kinetics/` with the two reassembled archives:

    export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
    d=2026-11-28
    gzip -dc "results/fine-native-three-node-az34-complete-pair-$d.json.gz" > "$work/fine-pair.json"
    python -W error finite_mass_qed_native_fine_archive_reclosure.py results results \
      "$work/fine-pair.json" "$work"/fine-native-three-node-az34-mesh{1,2}-$d.tar.gz |
      cmp - "results/native-fine-N34-recovery-reclosure-$d.json"
    python -W error -m unittest test_finite_mass_qed_native_fine_archive_reclosure
