# Complete fixed-pole check of the recovered native third-azimuth route

This finishes the [explicit recovered route](INDEPENDENT-NATIVE-THIRD-N34-RECOVERED-VALIDATION.md) on both complete 336-panel meshes. All 672 reconstructed panel outputs passed the published admission and structure checks. Comparing the raw outputs and their deterministic compressed archives gives the same receipt. The geometry separates 223 panels on one side of its signed partition and 113 on the other.

Against the corresponding independently archived reference on each mesh, the largest relative discrepancies are 4.13e-13 for the reported moments, 2.70e-13 for aggregate charge, and 3.32e-12 for signed charge. The existing 3e-5 gate passes without modification. These are discrepancies between implementations of this exact fixed-pole route and admission, **not errors relative to a continuum physical answer**. The distinct native stock run is not part of this receipt. No new physical population, hadronic closure, or relic result follows.

## Replay from the checked-in archives

Use a shell in `kinetics`. Join the archived reference parts at their numbered order, expand the saved pair, and compare both recovered archives. There is no need to extract the candidate tar files.

```sh
set -eu
d=2026-11-28
p=results
t=$(mktemp -d)
trap 'rm -rf "$t"' EXIT
gzip -dc "$p/fine-native-three-node-az34-complete-pair-$d.json.gz" > "$t/fine-pair.json"
for m in 1 2; do
  cat "$p/fine-native-three-node-az34-mesh$m-$d.tar.gz.part."* > "$t/fine-mesh$m.tar.gz"
done
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
python -W error finite_mass_qed_native_third_recovered_validate.py compare "$p" \
  "$t/fine-pair.json" "$t/fine-mesh1.tar.gz" "$t/fine-mesh2.tar.gz" \
  "$p/native-third-explicit-recovered-admission-$d.json" \
  "$p/recovered-native-third-N34-mesh1-$d.tar.gz" "$p/recovered-native-third-N34-mesh2-$d.tar.gz" \
  | cmp - "$p/recovered-native-third-N34-complete-$d.json"
python -W error -m unittest test_finite_mass_qed_native_third_recovered_complete
```
