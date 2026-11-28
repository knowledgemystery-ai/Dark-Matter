# Stable normalized response ordering does not make the chart shapes identical

Use the same complete weighted [1,15] × 10⁻⁶ samples and the [six-band normalized ordering](EARLY_POLE_NATIVE_SIX_BAND_NORMALIZED_ORDER.md). Treat each chart's **own** normalized inverse budget and its positive *band-integrated* affine slope budget as distinct six-entry vectors. Their total variation (TV) is the largest difference in normalized mass over any subset of the six bands.

For a subset with total coefficient in [a,b] and complement in [c,d], the subset weight is in [a/(a+d), b/(b+c)]. Compute all 64 subsets with rational fractions and subtract each pair of chart boxes. Every band difference is strictly resolved on these observed inputs. For number and scalar energy, only [1,3] × 10⁻⁶ has a larger normalized mass on the older chart. For centered energy the older chart is larger on the first two bands, [1,5] × 10⁻⁶. These sets realize both bounds on the corresponding TV.

| Chart comparison | Moment | Inverse TV | Affine-slope TV |
| --- | --- | ---: | ---: |
| D2/D4 | Number | 1.3882% | 1.3195% |
| D4/D8 | Number | 1.0935% | 0.9969% |
| D4/D8 | Scalar energy | 1.0934% | 0.9969% |
| D4/D8 | Centered scalar energy | 0.9965% | 0.8477% |

The second number change is smaller but remains distinct from zero under the observed two-mesh boxes. This is a statement about normalized six-band weights, not proof of spatial convergence, a bound on variation inside a band, or a physical spectrum.

From `kinetics/`:

    d=2026-11-28
    python -W error early_pole_native_six_band_shape_separation.py \
      "results/early-pole-native-d8-all-bands-corridor-$d.json" \
      "results/early-pole-native-lowest-d2d4-coefficient-boxes-$d.json" \
      "results/early-pole-native-lowest-d8-coefficient-boxes-$d.json" \
      "results/early-pole-native-six-band-normalized-order-$d.json" |
      cmp - "results/early-pole-native-six-band-shape-separation-$d.json"
    python -W error -m unittest test_early_pole_native_six_band_shape_separation
