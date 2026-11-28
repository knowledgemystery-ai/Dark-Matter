# The held sign pattern under one exact shared scalar-bin ramp

Replace the same held constant diagnostic occupancy by a restricted
test profile: on scalar bin j define

    n_j = n_held × (1 + s × (bin_midpoint_q − 8 × 10⁻⁶) / 10⁻⁵).

Use the identical original scalar bin edges and nonnegative bin values
on the six bins touched by the three completed matched apertures.
This changes only the prescribed diagnostic occupancy in the fixed
affine response. It does not evolve or fit a new distribution. No
value in the gap between the middle and upper apertures is used.

On each completed exact panel the two archived meshes give observed
component ranges for the inverse coefficient B and slope D. For a
required positive net, use the lower expression n_j D_low − B_high.
For a required negative net, use the upper n_j D_high − B_low.
Sum the relevant expressions across the exact supported rows.
Each sign requirement and each valued-bin positivity requirement
is a strict affine inequality in the applied tilt s. The common
open interval of slopes conservatively preserves all observed signs.

For number alone and for all three weighted ledgers together, the
same strict ramp interval is

    −0.312085749806456 < s < +0.054033471757015145.

The limiting negative slope is the D2 central **number loss**.
The limiting positive slope is the D8 upper **number loss**.
Both matrices of exact chart pairs reproduce before evaluating the
D2/D4/D8 sign checks. This covers only this one scalar-bin profile
family and the three already validated apertures. No arbitrary
nonconstant distribution, continuum error, or physical occupation
is claimed.

From kinetics/:

    export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
    d=2026-11-28
    p=$(mktemp -d)
    for m in 1 2; do
      python -W error early_pole_native_d8_middle_checkpoint_pack.py unpack         "results/fine-d8-middle-weighted-node-ledger-mesh$m-$d.jsonl.gz" "$p/mesh$m" "$m"
    done
    gzip -dc "results/early-pole-native-d8-middle-weighted-only-$d.json.gz" > "$p/core.json"
    python -W error early_pole_native_d8_three_band_ramp.py results results "$p" "$p/core.json" |
      cmp - "results/early-pole-native-d8-three-band-ramp-$d.json"
    python -W error -m unittest test_early_pole_native_d8_three_band_ramp
