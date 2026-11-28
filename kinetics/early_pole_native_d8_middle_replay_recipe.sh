#!/usr/bin/env bash
# Reproduce only complete admitted D8 archives and their signed companions.
set -euo pipefail
r=${1:?results directory}
s=$(mktemp -d)
trap 'rm -rf -- "$s"' EXIT
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 LC_ALL=C
d=2026-11-28
for i in 1 2; do
  f="$r/fine-d8-middle-weighted-node-ledger-mesh$i-$d.jsonl.gz"
  if ! test -f "$f"; then
    test -f "$f.part.000"
    cat "$f".part.* > "$s/mesh$i.jsonl.gz"
    f="$s/mesh$i.jsonl.gz"
  fi
  python -W error early_pole_native_d8_middle_checkpoint_pack.py unpack "$f" "$s/mesh$i" "$i"
done
core="$r/early-pole-native-d8-middle-weighted-only-$d.json"
if ! test -f "$core"; then
  gzip -dc "$core.gz" > "$s/core.json"
  core="$s/core.json"
fi
signed="$r/early-pole-native-d8-middle-signed-comparison-$d.json"
union="$r/early-pole-native-d8-central-middle-union-$d.json"
first="$r/early-pole-native-d8-middle-first-q-$d.json"
python -W error early_pole_native_d8_middle_weighted_run.py "$r" "$s" finish |cmp - "$core"
python -W error early_pole_native_d8_middle_signed_comparison.py "$r" "$s" "$core" |cmp - "$signed"
python -W error early_pole_native_d8_central_middle_union.py "$r" "$core" "$signed" |cmp - "$union"
python -W error early_pole_native_d8_middle_first_q.py "$r" "$s" "$core" |cmp - "$first"
