# Shared normalized ordering after adding the true lower cut

The [five-band ordering](EARLY_POLE_NATIVE_D8_FULL_NORMALIZED_ORDER.md) compared [3,15] × 10⁻⁶. Here both independently observed lower [1,3] coefficient boxes are added, and each chart/moment is re-normalized by its own positive inverse over [1,15]. At any nonzero nonnegative profile that is shared across charts and constant within each of the six exact bands, the older normalized gain and net are strictly smaller. A profile that is zero on every band gives equal normalized net −1.

| Older/newer | Admitted moment | Older/newer normalized gain upper bound | Older loss if newer is nonpositive, at least |
| --- | --- | ---: | ---: |
| D2/D4 | Number | 0.878242 | 12.1758% |
| D4/D8 | Number | 0.947736 | 5.2264% |
| D4/D8 | Scalar energy | 0.947736 | 5.2264% |
| D4/D8 | Centered scalar energy | 0.965008 | 3.4992% |

Bounds displayed conservatively. The added lowest band is limiting in all four comparisons. The new support weakens all four **global** order margins but does not overturn the weighted result. Re-normalization alone makes each old upper-band maximum smaller; the global deterioration is entirely due to the new lowest band. The proof recovers the exact previously certified upper coefficient extrema in a separate way: the two held net extrema and their two neutral ratios determine both affine coefficients, since the held point is strictly separated from neutrality. Dropping the lowest band then exactly reproduces the four old rational maxima; adding the lower boxes requires a new whole inverse denominator.

No result about unweighted [1,15], varying occupation *within* a band, absolute rate ordering, physical evolution, or continuum error follows from this result.

From `kinetics/`:

    d=2026-11-28
    python -W error early_pole_native_six_band_normalized_order.py \
      "results/early-pole-native-d8-all-bands-corridor-$d.json" \
      "results/early-pole-native-d8-full-normalized-order-$d.json" \
      "results/early-pole-native-lowest-d2d4-coefficient-boxes-$d.json" \
      "results/early-pole-native-lowest-d8-coefficient-boxes-$d.json" |
      cmp - "results/early-pole-native-six-band-normalized-order-$d.json"
    python -W error -m unittest test_early_pole_native_six_band_normalized_order
