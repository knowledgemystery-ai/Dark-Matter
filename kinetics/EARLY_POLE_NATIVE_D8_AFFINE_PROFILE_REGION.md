# Observed two-parameter profile region on the exact three apertures

Generalize the same six touched scalar bins from the earlier
fixed-anchor ramp. In each bin prescribe

    n_j = n_held × (u + s × (bin_midpoint_q − 8 × 10⁻⁶) / 10⁻⁵).

There is no new distribution inference or state evolution. The two
axes represent a change of anchor u and a single common slope s
in the same declared finite bin family. Keep all three matched
weighted apertures, all paired quadrature boxes, and their original
observed sign pattern. Do not evaluate omitted momentum ranges.

Each held sign and positivity constraint is an exact affine
inequality in u and s. The nominal point (1,0) passes strictly.
Intersect the corresponding semiclosed half-planes by solving every
pair of rational boundary lines. Admit a corner only if it satisfies
all other constraints. Check there is no recession ray. The result
describes the closure of the strictly allowed region. Boundary vertices
are **not** automatically strictly allowable, and individual coordinate
projections are **not** independent bounds forming a rectangle.

The all-three-moment closure has four vertices. Its separate u and s
projections are approximately [0.772108,1.076168] and
[−0.821797,0.123097]. The number-only closure is slightly wider:
[0.769883,1.076168] and [−0.821797,0.126917]. These are each projections
of their verified paired numerical profile regions; candidate interior
points must satisfy all constraints jointly. In particular, increasing
the latitude in one coordinate by changing the other does not imply
the same latitude at a fixed anchor. The code keeps the fixed-anchor
and zero-slope slices separately and archives every rational constraint.
The fixed-anchor slice matches its earlier comparator exactly. The earlier
constant comparator boxes totals rather than panels; the zero-slope
upper endpoint here is 3.72e-23 lower in occupation (relative 1.41e-14),
and the lower endpoints match in the reported binary arithmetic.

This is a test of one finite observed profile family, not a physical
photon population, a continuum quadrature bound, or a claim about
any missing q. The earlier constant and fixed-anchor calculations
are independent comparators, not superseded.

From kinetics/ and the accepted middle node archives:

    export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
    d=2026-11-28; p=$(mktemp -d)
    for i in 1 2; do
      python -W error early_pole_native_d8_middle_checkpoint_pack.py unpack         "results/fine-d8-middle-weighted-node-ledger-mesh$i-$d.jsonl.gz" "$p/mesh$i" "$i"
    done
    gzip -dc "results/early-pole-native-d8-middle-weighted-only-$d.json.gz" > "$p/core.json"
    python -W error early_pole_native_d8_affine_profile_region.py results results "$p" "$p/core.json" |
      cmp - "results/early-pole-native-d8-affine-profile-region-$d.json"
    python -W error -m unittest test_early_pole_native_d8_exact_affine_halfplanes \
      test_early_pole_native_d8_affine_profile_archive
