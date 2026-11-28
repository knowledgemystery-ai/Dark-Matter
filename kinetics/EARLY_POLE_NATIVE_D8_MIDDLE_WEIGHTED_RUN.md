# Exact weighted D8 middle worker and isolated method check

The [frozen 52-panel middle plan](EARLY_POLE_NATIVE_D8_MIDDLE_PLAN.md) uses the same held occupation as the exact older D4 clip. A coarse ((4,6,10,18)) arithmetic canary on the ordinary original middle panel 92 at (q=[6.4199789183,6.5073712375]	imes10^{-6}) compared full stock arithmetic and reflected real-Pauli. All nine panel coefficients agreed to (1.12	imes10^{-15}) relative. Preserve its stock row and all four real nodes. This is a method check, **not** a rate for the middle aperture.

The weighted middle worker uses two independent mesh directories and exact clipped indices 69–120. The one coarse canary may seed only its identical clipped-topology interior panel 93, verified against the stock reference; no fine panel is preseeded. Every record binds the middle plan, state, split support, pole, method and mesh. Do not admit a middle net unless both paired files contain all nodes and all per-panel components meet the (6	imes10^{-5}) gate. Compare on the identical older-chart aperture only; do not fill missing support by combining the central, middle and upper numbers.

```bash
cd kinetics
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
d=2026-11-28; scratch=$(mktemp -d)
cp "results/d8-middle-coarse-canary-checkpoints-$d/"* "$scratch/"
python -W error early_pole_native_d8_middle_coarse_canary.py results "$scratch" |
  cmp - "results/early-pole-native-d8-middle-coarse-canary-$d.json"
python -W error -m unittest test_early_pole_native_d8_middle_plan test_early_pole_native_d8_middle_weighted_run
scratch=$(mktemp -d)
python -W error early_pole_native_d8_middle_weighted_run.py results "$scratch" mesh1 &
pid1=$!
python -W error early_pole_native_d8_middle_weighted_run.py results "$scratch" mesh2 &
pid2=$!
wait "$pid1" && wait "$pid2" &&
  python -W error early_pole_native_d8_middle_weighted_run.py results "$scratch" finish
```
