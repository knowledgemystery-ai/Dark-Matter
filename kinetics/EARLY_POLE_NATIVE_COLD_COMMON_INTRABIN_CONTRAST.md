# A quantitative allowance for varying the shared occupation inside an interval

The [13-interval ordering](EARLY_POLE_NATIVE_COLD_COMMON_PROFILE_ORDER.md) originally made the common test profile constant inside each exact interval. For each positive gross measure (number, total or centered energy), divide forward and inverse coefficients by that chart's full retained gross inverse. Let (ell) be the minimum profile value in one interval and let its maximum be at most (hoell). The possible normalized D2 gain term is at most (ell(ho F_2-B_2)); D4's is at least (ell(F_4-ho B_4)). This uses the pointwise affine identity (S=F-B) and positivity of the **separate** forward and inverse measures. It does not assume a sign of the pointwise slope.

The comparison survives every admissible intrainterval profile if (hole(F_4+B_2)/(F_2+B_4)) in all 13 intervals. Using separate worst observed extrema across the two meshes, the following uniform values (rounded down) suffice:

| Held moment | Allowed maximum/minimum inside each interval | Sufficient bound on (lvert dlog n/dqvert) for positive differentiable (n) |
|---|---:|---:|
| Number | 1.02558096 | 84,506 |
| Total scalar energy | 1.02558051 | 84,506 |
| Centered scalar energy | 1.00151960 | 15,990 |

The centered moment limits an allowance common to all three: about **0.152% variation within each interval**. Separate intervals may still have independently chosen scales, including an identically zero interval. The derivative criterion merely implies the interval criterion via the maximum possible log change; neither is asserted necessary for an actual profile. This is an enclosure on the two held positive numerical measures, not a continuum quadrature-error bound or a physical photon history.

```bash
cd kinetics
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python -W error -m unittest test_early_pole_native_cold_common_intrabin_contrast
d=2026-11-28
python -W error early_pole_native_cold_common_intrabin_contrast.py results |
  cmp - "results/early-pole-native-cold-common-intrabin-contrast-$d.json"
```
