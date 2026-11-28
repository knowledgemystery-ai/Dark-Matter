# Align D2 and D4 to the frozen D8 raw upper aperture

The [predeclared upper plan](EARLY_POLE_NATIVE_D8_RAW_BAND_PLAN.md) selects (q=[1.0689130895889085	imes10^{-5},1.5	imes10^{-5}]). Its original D2/D4 coverage bounds counted whole panels and did not determine the exact clipped totals. Install the same lower edge in both old native ledgers by repeating only the children of D2 parent 33 and D4 parent 77. The upper edge is already native, and the central weighted band remains separate. This provides a direct old-chart comparator on identical retained geometry without touching either D8 job.

On each mesh, the split parent must recover all nine archived quantities, including the small inverse terms. Remove the finite scalar weights one exact occupied bin at a time; require affine and centered-energy closure. Compare raw coverage on the old charts against the original support-only plan bounds, and require both meshes to agree componentwise across the exact retained band. None of this estimates raw coverage or a full rate for D8.

```bash
cd kinetics
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
scratch=$(mktemp -d)
for mode in plan d2m1 d4m1 d2m2 d4m2; do
  python -W error early_pole_native_d8_upper_exact_d2d4_reference.py results "$scratch" "$mode"
done
python -W error early_pole_native_d8_upper_exact_d2d4_reference.py results "$scratch" finish
```

## Completed exact older-chart comparator

| Held chart | Retained panels | Raw forward coverage of its own full cold band | Raw inverse coverage of its own full cold band |
|---|---:|---:|---:|
| D2 | 16 | 80.3417% | 82.0027% |
| D4 | 31 | 84.1732% | 85.7310% |

On this common aperture, the D4/D2 raw forward and inverse number ratios are 0.104413 and 0.0860213, respectively; retaining the finite native scalar weights gives 0.115592 and 0.0950669. The split-parent components reclose within (1.60	imes10^{-13}) and the largest observed paired component difference over the new apertures is (3.46	imes10^{-13}). These exact clips agree with the previous support-only coverage bounds. None of these fractions or ratios estimates the still-independent D8 selected-band total, much less D8 full-band coverage.

```bash
d=2026-11-28
python -W error -m unittest test_early_pole_native_d8_upper_exact_d2d4_reference
python -W error early_pole_native_d8_upper_exact_d2d4_reference.py results \
  "results/d8-upper-exact-d2d4-patches-$d" finish |
  cmp - "results/early-pole-native-d8-upper-exact-d2d4-reference-$d.json"
```
