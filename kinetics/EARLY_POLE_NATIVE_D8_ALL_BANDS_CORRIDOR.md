# Preserve every band sign on the finite native [3,15] support

The [whole-range held corridor](EARLY_POLE_NATIVE_D8_FULL_HELD_CORRIDOR.md) preserves the sign of each *integrated* chart/moment sum. Gains in one band may cancel losses in another. Here the same verified five exact q bands are checked separately, at a **single shared constant** parent occupation. D2 still contributes number only; D4 and D8 contribute number, scalar energy and centered scalar energy (35 total constraints).

For positive coefficient boxes, the net is bounded by `[n Dₗ − Bᵤ, n Dᵤ − Bₗ]`. To preserve a verified gain the occupation must strictly exceed `Bᵤ/Dₗ`; to preserve a verified loss it must be strictly below `Bₗ/Dᵤ`. The code intersects these strict half-lines with rational arithmetic and fails closed if an original sign is ambiguous or the exact whole-range reference cannot be reproduced. Bounds below are rounded for display; see the receipt for exact fractions.

| Original signs to preserve | Safe open interval for n | Width vs. integrated-only interval |
| --- | --- | --- |
| Number on D2/D4/D8 | (2.45171873174, 2.64561110557) × 10⁻⁹ | 31.79% |
| All admitted moments | (2.45229695225, 2.64561110557) × 10⁻⁹ | 32.32% |

The two limiting constraints are **adjacent D8 bands**: the gain over [10,10.689130895889085] × 10⁻⁶ sets the lower edge (centered energy for the all-moment case; number otherwise); the number loss over [10.689130895889085,15] × 10⁻⁶ sets the upper edge. The all-moment interval extends about 5.18% below and 2.30% above the held nominal occupation. This is a sufficient strict interval for the observed coefficient boxes, not a necessary bound on the underlying kernel, a statement about individual panels, or a continuum result.

For reproduction, reuse the ten ordered inputs in the [whole-range replay instructions](EARLY_POLE_NATIVE_D8_FULL_HELD_CORRIDOR.md), prefixing the exact whole-range JSON as the first argument. Run `python -W error early_pole_native_d8_all_bands_corridor.py ...` and compare to [the machine receipt](results/early-pole-native-d8-all-bands-corridor-2026-11-28.json). Two reconstructions agreed byte-for-byte (SHA-256 `f91753662840efb08214aff85fccb2662f1b2be07915580ccaf43eb4fdcd093f`). No result for q below 3 × 10⁻⁶, no arbitrary-profile result and no physical or CLASS solution follow from this finite check.
