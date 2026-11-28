# Separate raw central changes from the explicit scalar weighting

The completed [stock D8 central aperture](EARLY_POLE_NATIVE_D8_CENTRAL_EXACT_CHART_COMPARISON.md) and the exact D2/D4 clips have identical (q=[3,5]	imes10^{-6}) edges. On each retained panel, remove its known finite scalar factors on the exact occupied scalar bin and keep the resulting fixed kernel. Then apply each of the three held scalar donor histograms separately to each of the three unchanged kernel tables. No angular integration, population evolution or mass change is substituted by a donor swap.

| Number coefficient, D8/D4 | Raw | With each chart's native scalar weights | Symmetric explicit occupation factor |
|---|---:|---:|---:|
| Forward | 0.202748 | 0.199999 | 0.992101 |
| Inverse | 0.176250 | 0.173689 | 0.992214 |

The factorization uses two orders for crossing occupancy and kernel; their average log changes add exactly to the native total log change. The explicit scalar-occupancy substitution accounts for about **0.49% of the forward log change** and **0.45% of the inverse log change** in this comparison. This does not identify a causal contribution from changed charged densities, masses, pole, or evolution. The two complete numerical mesh comparisons agree, and none of these numbers is an inferred raw **coverage fraction** or a full-band D8 estimate.

```bash
cd kinetics
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python -W error -m unittest test_early_pole_native_d8_central_weight_cross
d=2026-11-28
python -W error early_pole_native_d8_central_weight_cross.py results |
  cmp - "results/early-pole-native-d8-central-weight-cross-$d.json"
```
