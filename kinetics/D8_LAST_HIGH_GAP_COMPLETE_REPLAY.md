# Exact replay of the high-gap paired receipts

From kinetics/, restore the already accepted [8,10] node pair and
the new final-gap pair to separate scratch directories. The
frozen geometry import and separately named old reader are described
in [source custody](EARLY_POLE_NATIVE_D8_LAST_UPPER_GAP_SOURCE_CUSTODY.md).

    export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
    d=2026-11-28; p=$(mktemp -d); q=$(mktemp -d); can=$(mktemp -d)
    for i in 1 2; do
      python -W error early_pole_native_d8_8to10_checkpoint_pack.py unpack \
        "results/fine-d8-8to10-weighted-node-ledger-mesh$i-$d.jsonl.gz" "$p/mesh$i" "$i"
      python -W error early_pole_native_d8_last_upper_gap_pack.py unpack \
        "results/fine-d8-last-upper-gap-nodes-mesh$i-$d.jsonl.gz" "$q/mesh$i" "$i"
    done
    gzip -dc "results/early-pole-native-d8-8to10-weighted-only-$d.json.gz" > "$p/core.json"
    cp "results/d8-last-upper-gap-canary-nodes-$d/"*json* "$can/"
    canary="results/early-pole-native-d8-last-upper-gap-canary-$d.json"
    new="results/early-pole-native-d8-last-upper-gap-only-$d.json"
    old="results/early-pole-native-d8-last-upper-gap-older-ledger-$d.json"
    python -W error early_pole_native_d8_last_upper_gap_weighted.py \
      results "$q" "$p" "$p/core.json" "$can" "$canary" finish |cmp - "$new"
    python -W error early_pole_native_d8_last_upper_gap_matched.py \
      results "$q" "$p" "$p/core.json" "$can" "$canary" "$new" "$old" |
      cmp - "results/early-pole-native-d8-last-upper-gap-matched-$d.json"
    python -W error early_pole_native_d8_complete_upper_union.py \
      "results/early-pole-native-d8-8to10-joined-companion-$d.json" "$old" "$new" \
      "results/early-pole-native-d8-panel-sign-ledger-$d.json.gz" |
      cmp - "results/early-pole-native-d8-complete-upper-union-$d.json"
    python -W error -m unittest test_early_pole_native_d8_complete_upper_union \
      test_early_pole_native_d8_last_upper_gap_matched

Do not use an incomplete pair or change the 6e-5 admission gate.
Only the exact known q pieces and one common held occupation enter
the joins. The original upper and lower source files are unchanged.
