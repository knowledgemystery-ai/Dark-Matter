# Last upper-gap geometry for a future exact D8 comparison

The open interval in coverage between the work on [8e-6, 1e-5]
and the accepted exact upper aperture is [1e-5, 1.0689130895889085e-5].
Its endpoints are already nodes of the original stock D8 radial
partition. They open and close exactly eight panels (149–156).
The D8 upper comparison starts at 157; do not re-evaluate it.
There is no new split. Each prescribed mesh will need 32 or 64
radial nodes respectively.

Both earlier D2 meshes already have a unique exact path of two panels,
and both D4 meshes have six. These paths use the accepted lower cuts
and the independently accepted left child of the old upper cut.
The plan rebuilds their archive provenance, including the original
state and upper patch checksums, and rejects zero or multiple complete
paths. It does not convert a containing parent into an estimated row.

No D8 numerical calculation for this band was run. Before any such
launch, first collect and accept both complete 8–10 meshes, then freeze
a separate real-Pauli worker contract and repeat independent stock
arithmetic on an untouched panel. Use the original discrepancy gate.
Only a complete accepted result could be considered for stitching
this gap; the region below 3e-6 remains outside that comparison.

From kinetics/ with the complete accepted project receipts:

    export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
    python -W error early_pole_native_d8_last_upper_gap_plan.py results |
      cmp - results/early-pole-native-d8-last-upper-gap-plan-2026-11-28.json
    python -W error -m unittest test_early_pole_native_d8_last_upper_gap_plan
