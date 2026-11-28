# Validate the distinct recovered N34 route without filling historic prefixes

Run the [recovered worker](INDEPENDENT-NATIVE-THIRD-N34-RECOVERED-ROUTE.md) on real panels 3 and 329 at both prescribed meshes. These are one past and one future side of the same fixed-pole transfer sign crossing. All four rows satisfy the unchanged local affine, scalar, centered and independently accumulated charged energy checks, against the exact original interval identity and both recovery provenance hashes. Repacking the raw data and restoring the archives gives the same receipt. This result confirms the selected local checks and the new implementation's data path, not overall quadrature acceptance.

The comparison tool has distinct sample and complete modes. The complete mode requires every ordered panel on each of the two exact meshes, verifies the 223/113 charge sign partition, and evaluates the original 3 × 10⁻⁵ tolerance independently for number/scalar moments, charged totals and both signed charged groups. It retains either a passed or rejected **complete** numerical receipt. A recovery row can never be used to fill a historical checkpoint, and two sample panels cannot be accepted as a complete result. No spatial-limit or physical conclusion follows.

From `kinetics/` with the exact original accepted fine reference files reassembled:

    export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
    d=2026-11-28
    p=finite_mass_qed_native_third_recovered_validate.py
    A="results/native-third-explicit-recovered-admission-$d.json"
    python -W error "$p" compare results "$work/fine-pair.json" \
      "$work"/fine-native-three-node-az34-mesh{1,2}-$d.tar.gz "$A" \
      results/recovered-third-exact-two-signed-sample-mesh{1,2}-$d.tar.gz --sample |
      cmp - "results/recovered-third-exact-two-signed-sample-$d.json"
    python -W error -m unittest test_finite_mass_qed_native_third_recovered_validate

To collect an actually complete proof, use the pack command without `--sample` and compare both complete archives with the same provenance and no `--sample` flag. Report the recorded full tolerance checks without retuning them.
