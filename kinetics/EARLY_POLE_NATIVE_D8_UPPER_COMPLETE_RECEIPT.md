# Reproduce the accepted separate 38-panel D8 upper ledger

This raw and occupation-weighted comparison is restricted to the exact (q=[1.0689130895889085	imes10^{-5},1.5	imes10^{-5}]) aperture. It is neither the distinct stock weighted central calculation nor a full cold-band D8 result. The two source files retain every exact real-Pauli node, with both meshes, IDs, hashes and canonical per-node contracts.

```bash
cd kinetics
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python -W error -m unittest test_early_pole_native_d8_upper_checkpoint_pack test_early_pole_native_d8_upper_exact_comparison
d=2026-11-28; scratch=$(mktemp -d)
for m in 1 2; do
  python -W error early_pole_native_d8_upper_checkpoint_pack.py unpack \
    "results/d8-upper-native-real-mesh$m-$d.jsonl.gz" "$scratch/mesh$m" "$m"
done
python -W error early_pole_native_d8_planned_upper_real.py results "$scratch" reduce |
  cmp - "results/early-pole-native-d8-planned-upper-real-$d.json"
python -W error early_pole_native_d8_upper_exact_comparison.py results "$scratch" |
  cmp - "results/early-pole-native-d8-upper-exact-comparison-$d.json"
```

## Completed numerical result on the frozen aperture

All 38 panels of both meshes are present (152 coarse nodes and 304 fine nodes). The largest observed relative difference is (4.49	imes10^{-14}) for the raw totals and (1.91	imes10^{-13}) for any raw panel component. Both compressed ledger files round-trip to the exact original per-node bytes. The fine raw forward and inverse number totals are (1.6739085500	imes10^{-22}) and (4.4789471875	imes10^{-31}); the corresponding native scalar-weighted totals are (9.5861391357	imes10^{-14}) and (2.5361196090	imes10^{-22}). Keep these two versions separate.
