# Direct centered-q² measurements only on the three underconstrained shared intervals

The [affine-in-q² analysis](EARLY_POLE_NATIVE_COLD_COMMON_Q2_RAMP.md) resolves number and total energy on all 13 shared intervals from the original moments. For centered energy five ramp-direction bounds remain inconclusive, all in the first three intervals. Reevaluate only the original six D2 panels and twelve D4 panels that partition these intervals, with the exact same histories, stock angular method, scalar weights, and two original integration meshes.

Along with the original nine entries, accumulate a fourth row weighted by (q^2(E-m)). Validate the old terms panel by panel and require both meshes and every panel to be present. Dividing by the whole original gross inverse centered moment, the rising affine coefficient in an exact interval ([a,b]) is ((S_{Xq^2}-a^2S_X)/[(b-a)(b+a)B_X]). The falling coefficient is the complement. Keep the old bounds for the other ten intervals. An unresolved comparison is reported as such; no direct D8, continuous integration error, or physical occupation is inferred.

## Direct stock result

Both complete quadratures recover the original nine moments and both affine basis gains on every newly evaluated panel. They put the normalized D2/D4 centered-energy gain below one for both ramp directions in all three previously inconclusive intervals. Keeping the prior bounds elsewhere, the largest conservative observed ratio over every affine-in-(q^2) basis is **0.9988653771**. Thus the held weighted D2-vs-D4 order is retained for any common nonnegative profile in this class on the observed numerical measures, with no max/min restriction. The previously documented reversal witness still accurately describes what the **old moments alone** allowed; it is not a result of the stock quadrature.

```bash
cd kinetics
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python -W error -m unittest test_early_pole_native_cold_centered_q2_direct
d=2026-11-28
python -W error early_pole_native_cold_centered_q2_direct.py results \
  "results/centered-q2-direct-stock-checkpoints-$d" finish |
  cmp - "results/early-pole-native-cold-centered-q2-direct-$d.json"
```
