# A sufficient within-band contrast cap on the complete held support

The [constant-in-band ordering](EARLY_POLE_NATIVE_SIX_BAND_NORMALIZED_ORDER.md) does not cover arbitrary sampled variation *within* a band. Reconstruct the same two meshes on six exact bands, retaining the measured, positive gross forward F and inverse B separately. Recheck that the reconstructed B and signed affine slope D agree exactly with the previous arithmetic mechanism and that F = B+D closes to the original numerical precision. Divide each chart/moment by its own whole-support inverse budget, using opposite endpoints for rigorous interval division of the observed boxes.

If a nonempty band has minimum sampled occupation m and maximum at most Cm on the union of both chart sample sets, the normalized old gain is at most m(C F_old_upper − B_old_lower). The normalized newer gain is at least m(F_new_lower − C B_new_upper). A band identically zero contributes neither. Hence the sufficient strict contrast cap is the minimum over bands of

    (F_new_lower + B_old_lower) / (F_old_upper + B_new_upper).

This uses independent positive gross measures, not an assumption that the signed affine slope is pointwise positive. It is a sufficient finite-sample bound, not an optimized allowable profile variation or a physical distribution statement.

## Result

| Older/newer | Moment | Sufficient strict max/min cap | At C = 1.03, older loss if newer is nonpositive, at least |
| --- | --- | ---: | ---: |
| D2/D4 | Number | 1.13863897 | 9.5411% |
| D4/D8 | Number | 1.05514697 | 2.3832% |
| D4/D8 | Scalar energy | 1.05514669 | 2.3832% |
| D4/D8 | Centered scalar energy | 1.03626145 | 0.6042% |

The table is rounded conservatively. All four limits are set by the newly included [1,3] × 10⁻⁶ band. The 1.10 trial from [the five-band comparison](EARLY_POLE_NATIVE_D8_FULL_NORMALIZED_ORDER.md) is therefore not certified for every moment on the full support by these bounds. That failure to certify is not a counterexample; the 1.03 trial is certified. In the last column, loss is in units of the older chart's own complete inverse measure. The two fully independent reconstructions gave the same JSON bytes (SHA-256 `2e75804bec324fe71e6bd125cd8a83c8f1720118fd2f1a6e9314bdc8325b9df7`).

## Reproduction

Use the exact already published lower archives and upper restoration directories. The final ten parameters are in the same order as in the [whole-range upper replay](EARLY_POLE_NATIVE_D8_FULL_HELD_CORRIDOR.md). The lower D8 canonical JSON is extracted and independently checked against the packed inputs in the [full support replay](EARLY_POLE_NATIVE_FULL_COLD_SUPPORT.md).

    d=2026-11-28
    lo24="results/early-pole-native-lowest-d2d4-coefficient-boxes-$d.json"
    lo8="results/early-pole-native-lowest-d8-coefficient-boxes-$d.json"
    upper="results/early-pole-native-d8-complete-upper-union-$d.json"
    python -W error early_pole_native_six_band_within_contrast.py "$lo24" "$lo8" \
      "results/early-pole-native-d8-all-bands-corridor-$d.json" \
      "results/early-pole-native-d8-full-normalized-order-$d.json" \
      "results/early-pole-native-d8-full-held-corridor-$d.json" \
      "results/early-pole-native-six-band-normalized-order-$d.json" \
      "results/cold-lowest-exact-aperture-patches-$d" \
      "results/early-pole-native-cold-lowest-exact-aperture-$d.json" \
      "results/early-pole-native-cold-lowest-signed-moments-$d.json" \
      "results/early-pole-native-d8-lowest-geometry-plan-$d.json" "$upper" \
      "results/d8-lowest-coarse-canary-nodes-$d" \
      "results/early-pole-native-d8-lowest-coarse-canary-$d.json" "$x/restore" "$low" \
      "$upper_results" "$lower_results" "$high_results" "$middle_restored" \
      "$middle_core" "$eight_collected" "$high_collected" \
      "$high_canary_parent" "$upper" "$earlier_affine_receipt" |
      cmp - "results/early-pole-native-six-band-within-contrast-$d.json"
    python -W error -m unittest test_early_pole_native_six_band_within_contrast
