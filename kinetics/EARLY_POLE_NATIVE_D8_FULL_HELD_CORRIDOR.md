# Strict constant-held occupation windows on the exact [3,15] joined range

Recover every original matched coefficient pair on five adjacent
finite q bands. Take independent minima and maxima of the two inverse
and affine coefficients in every completed panel before summing.
At a nonnegative constant target, gain requires n D_lower > B_upper;
loss requires n D_upper < B_lower. Reclose the previously joined
held-n signs before changing the test parameter.

| Required integrated signs | Strict common open occupation interval, rounded |
|---|---|
| D2 number loss, D4 and D8 number gains | (2.3086294794274255e-9, 2.9185196144042037e-9) |
| Same number signs and both D4/D8 admitted energy gains | (2.3203016942608733e-9, 2.9185196144042037e-9) |

The lower constraint is D4 number for the first and D4 centered
energy for the second; the upper constraint is D2 number in both.
The shared original constant can be lowered about 10.283% or raised
about 12.847% within the second observed window. Exact open endpoints
and all individual neutral intervals are in the result. D2 energy
is not inferred from a prior number-only source.

These checks apply to each sum across the whole finite q interval.
They do not guarantee preservation of each individual subband sign,
an arbitrary profile response, or a physical/continuum limit.

From kinetics/ with both original restored middle meshes and original
8–10 and high-gap collection directories (each containing its
restored subdirectory and canonical receipt), use:

    python -W error early_pole_native_d8_full_held_corridor.py \
      "$upper_results" "$lower_results" "$high_results" \
      "$middle_restored" "$middle_core" "$eight_collected" "$high_collected" \
      "$high_canary_parent" "$complete_join" "$earlier_affine_receipt" |
      cmp - results/early-pole-native-d8-full-held-corridor-2026-11-28.json
    python -W error -m unittest test_early_pole_native_d8_full_held_corridor

The high canary parent contains a canary subdirectory with the exact
raw nodes and the original canary JSON. Every earlier scope is
admitted independently before the coefficient sums.
