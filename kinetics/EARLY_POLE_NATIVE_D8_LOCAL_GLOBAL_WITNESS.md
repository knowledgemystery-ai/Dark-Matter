# Integrated sign stability does not preserve the native band pattern

On the finite [3,15] × 10⁻⁶ support, choose a single *constant* occupation for all panels. At both occupations below, the seven admitted integrated signs remain unchanged: D2 number stays negative and each D4/D8 admitted number or energy moment stays positive. Nevertheless, six of the 35 admitted subband/moment signs reverse definitively in each case. The other 29 local signs stay fixed.

| Held factor relative to the nominal occupation | D4 reversal (all three admitted moments) | D8 reversal (all three) |
| --- | --- | --- |
| 0.93 | [5,8] gain to loss | [10,10.689130895889085] gain to loss |
| 1.04 | [8,10] loss to gain | [10.689130895889085,15] loss to gain |

All q bounds in the table are in units of 10⁻⁶. These are strict finite witnesses, not endpoint ambiguities: exact rational comparisons put each held test occupation inside the original integrated corridor and outside the complete local neutral interval for every claimed reversal. They refute identifying the integrated sign with the direction of every resolved contribution. They do not imply a physical distribution or a dynamical instability.

From `kinetics/` run:

    d=2026-11-28
    python -W error early_pole_native_d8_local_global_witness.py \
      "results/early-pole-native-d8-full-held-corridor-$d.json" \
      "results/early-pole-native-d8-all-bands-corridor-$d.json" |
      cmp - "results/early-pole-native-d8-local-global-witness-$d.json"
    python -W error -m unittest test_early_pole_native_d8_local_global_witness
