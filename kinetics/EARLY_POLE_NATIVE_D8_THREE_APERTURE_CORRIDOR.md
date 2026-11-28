# Common held occupancy window across three exactly admitted weighted apertures

Use the observed paired per-panel extrema and one constant diagnostic
n. The already completed central [3,5] × 10⁻⁶ and middle [5,8] × 10⁻⁶
have observed signs D2−, D4+, D8+ for the three ledgers. The disjoint
upper [1.0689130895889085 × 10⁻⁵,1.5 × 10⁻⁵] has three observed
negative ledgers at each of those levels. To preserve a positive sign,
n must be greater than the upper observed box on the neutral root
B/D; to preserve a negative sign, n must be below its lower box.
Each root is computed from the paired panel extrema with positive
gross/affine coefficients required.

| Required ledgers | Strict common n interval | Lower limiter | Upper limiter |
|---|---|---|---|
| Number | (2.4355625389929105, 2.645611105570083) × 10⁻⁹ | D4 middle number | D8 upper number |
| Number, scalar energy, centered scalar energy | (2.4419797062943752, 2.645611105570083) × 10⁻⁹ | D4 middle centered energy | D8 upper number |

The new middle constraint raises the lower endpoint but does not replace
the upper bound. The held n=2.586253803697513 × 10⁻⁹ lies in both windows.
This only certifies the observed sign pattern inside the declared
paired numerical boxes, not arbitrary profiles, continuum errors,
the physical photon occupation, or omitted intervals. In particular
the gap between middle and upper is untouched. No mixing of raw
and weighted upper ledgers is used.

From kinetics/:

    export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
    d=2026-11-28
    work=$(mktemp -d)
    for m in 1 2; do
      python -W error early_pole_native_d8_middle_checkpoint_pack.py unpack         "results/fine-d8-middle-weighted-node-ledger-mesh$m-$d.jsonl.gz" "$work/mesh$m" "$m"
    done
    gzip -dc "results/early-pole-native-d8-middle-weighted-only-$d.json.gz" >"$work/core.json"
    python -W error early_pole_native_d8_three_aperture_corridor.py results results "$work" "$work/core.json" |
      cmp - "results/early-pole-native-d8-three-aperture-corridor-$d.json"
    python -W error -m unittest test_early_pole_native_d8_three_aperture_corridor
