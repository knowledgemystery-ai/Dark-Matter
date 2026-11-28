# Freeze the missing middle weighted D8 aperture before measuring it

Both the [weighted stock central](EARLY_POLE_NATIVE_D8_CENTRAL_EXACT_CHART_COMPARISON.md) and [separate raw upper](EARLY_POLE_NATIVE_D8_UPPER_COMPLETE_RECEIPT.md) gates are complete. Neither establishes the D8 sign at (q=[5,8]	imes10^{-6}). The [exact D4 clip](EARLY_POLE_NATIVE_D4_CLIPPED_NEXT_BAND.md) was positive there at the same held diagnostic; whether the D8 sign remains positive is the next independent question, not an input assumption.

Freeze this prospective **weighted** middle aperture using only the exact existing native D8 topology. It intersects original native hosts 68–119. Install two exact ends to make 52 clipped panels with indices 69–120 on the split topology, without changing either completed aperture. Select one ordinary middle point, (q=6.5	imes10^{-6}), which lies in original panel 92. Use it for a stock-versus-real-Pauli numerical-method canary before evaluating the whole middle. A successful canary is not a rate or sign for the aperture.

```bash
cd kinetics
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
d=2026-11-28
python -W error -m unittest test_early_pole_native_d8_middle_plan
python -W error early_pole_native_d8_middle_plan.py results |
  cmp - "results/early-pole-native-d8-middle-plan-$d.json"
```
