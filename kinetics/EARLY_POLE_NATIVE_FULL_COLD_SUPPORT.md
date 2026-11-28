# Native held cold support with the exact lower cut

The earlier [range join](EARLY_POLE_NATIVE_D8_LAST_UPPER_GAP_COMPLETE.md) stops at q=3 × 10⁻⁶, so cannot answer the sign for the full chosen [1,15] × 10⁻⁶ aperture. The [admitted D8 low geometry](EARLY_POLE_NATIVE_D8_LOWEST_ADMISSION.md) supplies exactly 36 panels on each of two meshes with 144 and 288 angular records. Require the original same-pole canary, exact node identities and closure on both weighted and raw ledgers. Archive both native meshes losslessly and replay the original reducer after restoring every node byte-for-byte.

The join uses the independently reproduced D8 low ledger and [D2/D4 low held boxes](EARLY_POLE_NATIVE_COLD_LOWEST_SIGNED_MOMENTS.md), followed by the already accepted [3,15] ledger. Exact numerical bounds are added at the identical fixed occupation before rounding for display. D2 remains number-only. No uniform or continuum sign, photon population, wider support or CLASS solution is implied.

Both complete lower D8 reductions pass the unchanged 6 × 10⁻⁵ gate; the maximum weighted and raw observed drift is 2.54 × 10⁻¹³. The lower D8 number, scalar-energy and centered-energy signs are all positive. The lower number value is +5.24612784121 × 10⁻¹⁹. Including this lower aperture preserves each admitted previous integrated sign:

| Chart | Number | Scalar energy | Centered scalar energy |
| --- | ---: | ---: | ---: |
| D2 | −1.98252900094 × 10⁻¹⁶ | not admitted | not admitted |
| D4 | +1.03505321314 × 10⁻¹⁷ | +8.94997520994 × 10⁻²¹ | +9.16203434088 × 10⁻²⁶ |
| D8 | +4.22695443774 × 10⁻¹⁸ | +3.63815599485 × 10⁻²¹ | +3.92409279399 × 10⁻²⁶ |

Values are rounded from strict boxes; the joined machine receipt includes the two exact contributing endpoints per moment. The stronger local-sign counterexamples remain on their independently validated [3,15] segment.

## Replay the result

From `kinetics/` with the exact plan, complete upper ledger, and the original canary fixtures described in the low admission notes:

    d=2026-11-28
    x=$(mktemp -d)
    ar="$PWD/results/native-d8-lowest-archive-$d"
    canary_raw_directory="$PWD/results/d8-lowest-coarse-canary-nodes-$d"
    low="$x/low.json"
    gzip -dc "results/early-pole-native-d8-lowest-complete-$d.json.gz" > "$low"
    verified_lowest_receipt_sha256=37723fe26fda39ab498f600fd618daf2150a16639670db68eb2c36ce2b41a29d
    printf '%s  %s\n' "$verified_lowest_receipt_sha256" "$low" | sha256sum -c -
    for i in 1 2; do
      a="fine-d8-lowest-native-mesh$i-$d.jsonl.gz"
      (cd "$ar"; sha256sum -c "mesh$i-parts.sha256")
      cat "$ar/$a".part-* > "$x/$a"
      (cd "$x"; sha256sum -c "$ar/mesh$i-complete.sha256")
      python -W error early_pole_native_d8_lowest_pack.py unpack \
        "$x/$a" "$x/restore/mesh$i" "$i" | cmp - "$ar/asset-$i.json"
    done
    python -W error early_pole_native_d8_lowest_weighted_run.py \
      results "results/early-pole-native-d8-lowest-geometry-plan-$d.json" \
      "results/early-pole-native-d8-complete-upper-union-$d.json" \
      "$canary_raw_directory" "results/early-pole-native-d8-lowest-coarse-canary-$d.json" \
      "$x/restore" finish | cmp - "$low"
    python -W error early_pole_native_full_cold_support.py \
      "results/early-pole-native-cold-lowest-signed-moments-$d.json" \
      "$low" \
      "results/early-pole-native-d8-complete-upper-union-$d.json" \
      "$verified_lowest_receipt_sha256" |
      cmp - "results/early-pole-native-full-cold-support-$d.json"
    python -W error -m unittest test_early_pole_native_full_cold_support
