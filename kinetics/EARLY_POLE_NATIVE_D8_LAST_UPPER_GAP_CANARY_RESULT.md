# Actual stock and real-Pauli check inside the final high gap

The complete accepted [8–10 archive](EARLY_POLE_NATIVE_D8_8TO10_COMPLETE.md)
is the prerequisite. This independent check uses only exact original
coarse panel 152 inside the last unmeasured gap, at q from
1.0258066630394799e-5 to 1.0346267858679919e-5. The held state, pole,
radial points, positive scalar factors and previous comparison
gate are unchanged.

All four reflected real-Pauli nodes and the independent stock row
were actually computed. The maximum relative discrepancy among the
nine weighted coefficients is 1.7763568394002505e-15, below the
predeclared 2e-12 arithmetic gate. Their original bytes and
per-node hashes are retained and the canary receipt replays exactly.
This is not a matched two-mesh aperture result, an angular error
bound, or a test of the integral across the entire high gap.

From kinetics/ with the original accepted preceding archives:

    export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
    d=2026-11-28; p=$(mktemp -d); q=$(mktemp -d)
    for i in 1 2; do
      python -W error early_pole_native_d8_8to10_checkpoint_pack.py unpack \
        "results/fine-d8-8to10-weighted-node-ledger-mesh$i-$d.jsonl.gz" "$p/mesh$i" "$i"
    done
    gzip -dc "results/early-pole-native-d8-8to10-weighted-only-$d.json.gz" >"$p/core.json"
    cp "results/d8-last-upper-gap-canary-nodes-$d/"*json* "$q/"
    python -W error early_pole_native_d8_last_upper_gap_canary.py results "$q" "$p" "$p/core.json" |
      cmp - "results/early-pole-native-d8-last-upper-gap-canary-$d.json"
