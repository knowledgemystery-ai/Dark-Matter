# Exact weighted 8–10 aperture: archive and replay

The original held chart, simple scalar-bin factors, Pauli
arithmetic checks and 30 exact patches are frozen. Both
native workers must be complete and unlocked. Pack all 120
coarse and 240 fine records with the existing exact-byte
checkpoint packer, then unpack to an empty directory. The
original finish reducer must produce the exact same JSON from
the original and restored node directories. No counts or
prefixes imply an admitted local result.

From kinetics/ with the original geometry, states and patches:

    export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
    d=2026-11-28; p=$(mktemp -d)
    for i in 1 2; do
      python -W error early_pole_native_d8_8to10_checkpoint_pack.py unpack \
        "results/fine-d8-8to10-weighted-node-ledger-mesh$i-$d.jsonl.gz" "$p/mesh$i" "$i"
    done
    gzip -dc "results/early-pole-native-d8-8to10-weighted-only-$d.json.gz" >"$p/core.json"
    python -W error early_pole_native_d8_8to10_weighted_run.py results "$p" finish |cmp - "$p/core.json"
    python -W error early_pole_native_d8_8to10_joined_companion.py results "$p" "$p/core.json" \
      "results/early-pole-native-d8-central-middle-union-$d.json" |
      cmp - "results/early-pole-native-d8-8to10-joined-companion-$d.json"
    python -W error early_pole_native_d8_8to10_first_q.py results "$p" "$p/core.json" |
      cmp - "results/early-pole-native-d8-8to10-first-q-$d.json"
    python -W error early_pole_native_d8_8to10_scalar_cross.py results "$p" "$p/core.json" |
      cmp - "results/early-pole-native-d8-8to10-scalar-cross-$d.json"
    python -W error early_pole_native_d8_8to10_sampled_sign.py results "$p" "$p/core.json" |
      cmp - "results/early-pole-native-d8-8to10-sampled-sign-$d.json"
    python -W error -m unittest test_early_pole_native_d8_8to10_joined_companion \
      test_early_pole_native_d8_8to10_scalar_cross

Known adjoining high gap [1.0e-5, 1.0689130895889085e-5]
is not part of this finite aperture. Do not join it by
interpolation, nor extrapolate from the old exact upper
quadrature to cover that gap.
