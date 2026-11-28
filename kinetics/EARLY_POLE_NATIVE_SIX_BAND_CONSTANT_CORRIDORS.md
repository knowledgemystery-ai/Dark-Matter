# The complete six-band held sign corridors

Add the true matched lower [1,3] × 10⁻⁶ aperture to the already accepted five adjacent bands. Use the original two meshes and positive paired affine boxes, not interpolation across a former gap. Reproduce the [joined signs](EARLY_POLE_NATIVE_FULL_COLD_SUPPORT.md) and the independently saved [five-band restrictions](EARLY_POLE_NATIVE_D8_ALL_BANDS_CORRIDOR.md). A single chosen constant can preserve either each band sign separately or only each integrated chart/moment sign. These are different constraints. D2 remains number-only.

| Signs preserved across the chosen [1,15] support | Number only, open interval × 10⁻⁹ | All admitted moments, open interval × 10⁻⁹ |
| --- | --- | --- |
| Each exact band separately | (2.45171873174, 2.64561110557) | (2.45229695225, 2.64561110557) |
| Each integrated chart total | (2.29937065803, 2.90893019522) | (2.31563235927, 2.90893019522) |

The two local intervals are **exactly unchanged** from [3,15]: all seven lower signs add strict constraints, but none of the new constraints binds. The narrowest lower local requirement remains the same D8 high-gap gain, and the upper bound the adjacent D8 loss. In the integrated all-moment window, adding the lower cut shifts the lower endpoint down about 4.67 × 10⁻¹² and the upper endpoint down about 9.59 × 10⁻¹²; neither interval contains the other. At n=2.318 × 10⁻⁹, the new seven integrated signs all hold but the older D4 centered sign reverses. At n=2.914 × 10⁻⁹ the old signs all hold but the new integrated D2 number sign reverses. Both comparisons are strictly beyond the opposite neutral endpoints, not failures merely to certify. These are finite held diagnostics, not an evolving population, physical instability, spatial limit, or CLASS result.

## Replay

The last ten inputs are in the [complete upper reconstruction order](EARLY_POLE_NATIVE_D8_FULL_HELD_CORRIDOR.md). Unpack the exact lower D8 archives as in the [complete chosen support replay](EARLY_POLE_NATIVE_FULL_COLD_SUPPORT.md), with `$low` the verified uncompressed lower canonical JSON and `$x/restore` its restored paired tree. For common repo paths from `kinetics/`:

    d=2026-11-28
    lo24="results/early-pole-native-lowest-d2d4-coefficient-boxes-$d.json"
    lo8="results/early-pole-native-lowest-d8-coefficient-boxes-$d.json"
    plan="results/early-pole-native-d8-lowest-geometry-plan-$d.json"
    upper="results/early-pole-native-d8-complete-upper-union-$d.json"
    canary="results/early-pole-native-d8-lowest-coarse-canary-$d.json"
    python -W error early_pole_native_lowest_d2d4_coefficient_boxes.py results \
      "results/cold-lowest-exact-aperture-patches-$d" \
      "results/early-pole-native-cold-lowest-exact-aperture-$d.json" \
      "results/early-pole-native-cold-lowest-signed-moments-$d.json" | cmp - "$lo24"
    python -W error early_pole_native_lowest_d8_coefficient_boxes.py results \
      "$plan" "$upper" "results/d8-lowest-coarse-canary-nodes-$d" "$canary" \
      "$x/restore" "$low" | cmp - "$lo8"
    python -W error early_pole_native_six_band_constant_corridors.py "$lo24" "$lo8" \
      "results/early-pole-native-d8-full-held-corridor-$d.json" \
      "results/early-pole-native-d8-all-bands-corridor-$d.json" \
      "results/early-pole-native-full-cold-support-$d.json" \
      "$upper_results" "$lower_results" "$high_results" "$middle_restored" \
      "$middle_core" "$eight_collected" "$high_collected" \
      "$high_canary_parent" "$upper" "$earlier_affine_receipt" |
      cmp - <(gzip -dc "results/early-pole-native-six-band-constant-corridors-$d.json.gz")
    python -W error -m unittest test_early_pole_native_six_band_constant_corridors

All merged arithmetic uses exact fractions; numerical tables are rounded for display. A display rounding is not an additional admission threshold.
