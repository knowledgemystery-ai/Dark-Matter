# Measure the first q moment on the dominant low D2 child

The [exact five-band gross mean audit](EARLY_POLE_NATIVE_COLD_EXACT_BANDED_MEAN.md) could not determine the sign of the D4–D2 weighted mean shift in ([1,3]	imes10^{-6}) from mass and centered energy alone. Replaying the existing radial nodes without their individual weights narrows the possible means somewhat, but still permits both signs. The already admitted D2 child from (2.459599833865599	imes10^{-6}) to (3	imes10^{-6}) alone supplies about 97% of the D2 mean interval width, so re-evaluate only that child and store its missing first q moment. Reuse the exact D2 state, stock pole, occupied scalar bin, panel, and both original radial/angular rules. No additional D4 panel or incomplete D8 data is used.

The two replays recover the other nine entries on the selected child to floating-point precision. The largest observed two-mesh relative difference over all twelve reconstructed entries is (3.27	imes10^{-13}). Replace only that child's chord/Jensen interval by its directly calculated quadrature q moment; keep every other D2/D4 panel enclosed by the previously stored moments.

| Gross weighted measure on the lowest band | Refined D4−D2 mean-q interval |
|---|---:|
| Forward | (+0.61970) to (+2.63721) in units of (10^{-9}) |
| Inverse | (+0.83200) to (+2.84820) in units of (10^{-9}) |

Both held mesh comparisons now put the lowest weighted mean higher on D4. The added information is from one directly observed quadrature moment, not proof of a continuous integration error bound or an inferred physical spectrum. The [old moment-only intervals](EARLY_POLE_NATIVE_COLD_EXACT_BANDED_MEAN.md) remain valid and do not decide this sign on their own.

```bash
cd kinetics
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python -W error -m unittest test_early_pole_native_cold_lowest_direct_momentum
d=2026-11-28
p="results/lowest-direct-q-moment-child-$d"
python -W error early_pole_native_cold_lowest_direct_momentum.py results refine "$p/mesh1.json" "$p/mesh2.json" |
  cmp - "results/early-pole-native-cold-lowest-direct-momentum-$d.json"
# To reproduce a new child's raw receipt, use mesh1 or mesh2 instead of refine.
```
