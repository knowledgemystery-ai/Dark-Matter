# The selected upper first momentum rises across D2, D4 and D8

Use only the [complete selected upper D8 reference](EARLY_POLE_NATIVE_D8_UPPER_COMPLETE_RECEIPT.md) on its frozen exact aperture, and [both exact older clips](EARLY_POLE_NATIVE_D8_UPPER_EXACT_D2D4_REFERENCE.md). The D8 archive holds every original radial node (q), weight and checked angular coefficient. Integrate the positive gross forward/inverse number coefficient times (q) directly from those nodes, with and without the finite scalar factors. Check that the sum without the extra (q) reproduces the original four admitted number coefficients. For old charts, retain the conservative centered-energy chord/Jensen bounds; no interpolation of their momentum profiles is used.

| Held gross mean | D4 minus D2 (units (10^{-9})) | D8 minus D4 (units (10^{-9})) |
|---|---:|---:|
| Native weighted forward | 55.96–58.56 | 33.35–34.00 |
| Native weighted inverse | 58.01–60.59 | 35.06–35.71 |
| Raw forward | 70.72–72.99 | 42.35–42.94 |
| Raw inverse | 73.50–75.75 | 43.79–44.38 |

Each observed mean increases; its second increment is smaller on this aperture in both versions. That observed ordering does not establish a spatial limit or quantify the D8 continuum error. It does not describe the signed net, judge D8 full-band coverage, or identify a physical occupation.

```bash
cd kinetics
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python -W error -m unittest test_early_pole_native_d8_upper_first_q
d=2026-11-28
python -W error early_pole_native_d8_upper_first_q.py results |
  cmp - "results/early-pole-native-d8-upper-first-q-$d.json"
```
