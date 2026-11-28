# A shared nonnegative profile cannot reverse the held D2/D4 gain ordering

From the [exact matched partitions](EARLY_POLE_NATIVE_COLD_EXACT_PAIRED_BANDS.md), intersect the complete D2 and D4 native edge sets after the admitted splits. This gives 13 shared intervals, more than the five reporting bands. Assign an arbitrary nonnegative test photon occupation (n_j) to each of the 13 intervals, constant within that interval and identical for the two charts. Preserve the finite native scalar Bose weights.

For one moment, write (a_{L,j}=S_{L,j}/B_L), where (S_{L,j}>0) is the gain slope on interval (j) for chart (L), and (B_L>0) is its full retained gross inverse moment. The normalized affine net is (sum_j n_j a_{L,j}-1). If (a_{2,j}lekappa a_{4,j}) on every interval, nonnegativity gives
[
(mathrm{net}_2/B_2)+1lekappa[(mathrm{net}_4/B_4)+1].
]
The largest interval ratio is the sharp bound on each individual mesh because a test profile can concentrate on that interval. For the cross-mesh enclosure use independently observed numerator maxima and denominator minima.

| Moment | Safe upper ratio (kappa) | If D4 is nonpositive, D2 loses at least this fraction of gross inverse |
|---|---:|---:|
| Number | 0.975057095 | 2.49429% |
| Full energy | 0.975057528 | 2.49425% |
| Centered energy | 0.998482705 | 0.15173% |

Thus no such shared profile can make D2 gain while D4 loses in the same whole retained moment. The ratios are ordered across these 13 **interval averages**, not across individual momenta. This claim does not extend to arbitrary changes inside the intervals or to a physical photon history. No D8 data or continuum error estimate is used.

Removing the scalar weights changes the algebra and removes the ordering. As a counterfactual **raw-kernel** example, set (n=2.24817	imes10^{-4}) only on the lowest shared interval, zero elsewhere. The normalized raw number rates are +0.379417 (D2) and −0.1 (D4) on both held meshes. This does not contradict the weighted inequality or propose a physical occupation.

```bash
cd kinetics
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python -W error -m unittest test_early_pole_native_cold_common_profile_order
d=2026-11-28
python -W error early_pole_native_cold_common_profile_order.py results |
  cmp - "results/early-pole-native-cold-common-profile-order-$d.json"
```
