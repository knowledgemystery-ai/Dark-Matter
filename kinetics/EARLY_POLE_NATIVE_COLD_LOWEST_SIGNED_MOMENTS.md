# Reopen the original exact lower cut for signed moments

On the fixed interval [1,3] × 10⁻⁶, replay the exactly matched retained D2 and D4 panels from [the accepted number-only aperture](EARLY_POLE_NATIVE_COLD_LOWEST_EXACT_APERTURE.md). Recover the same paired original states, the untouched panels and the exact split at 3 × 10⁻⁶. Recover the original receipt before using the already available weighted columns for D4 scalar energy and centered energy. D2 remains number-only, even though the input files contain other columns.

| Chart and moment | Signed observed value (rounded) |
| --- | ---: |
| D2 number | −2.10556797243 × 10⁻¹⁷ |
| D4 number | +1.52407703680 × 10⁻¹⁸ |
| D4 scalar energy | +1.31784313445 × 10⁻²¹ |
| D4 centered scalar energy | +6.34231409996 × 10⁻²⁷ |

These are rational observed two-mesh box sums at the fixed test occupation. The prior number aperture is compared including its original patch, sign and mesh gates; retaining the rational bounds avoids intermediate roundoff in a later contiguous support join. This is not a continuum error estimate or a physical spectrum.

From `kinetics/`:

    d=2026-11-28
    python -W error early_pole_native_cold_lowest_signed_moments.py results \
      "results/cold-lowest-exact-aperture-patches-$d" \
      "results/early-pole-native-cold-lowest-exact-aperture-$d.json" |
      cmp - "results/early-pole-native-cold-lowest-signed-moments-$d.json"

The two reconstructions agree byte-for-byte (SHA-256 `987ae6727957c1acd5e595ef1b9d24f74885d82246b6c305a1b9de631bf96104`).
