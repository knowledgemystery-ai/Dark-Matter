# Exact sign robustness under independent held scalar-bin redistribution

The two-parameter profile region leaves open what happens when the six
touched bins can vary independently. Use the exact same three matched
apertures, two numerical mesh ledgers, held occupation and 27 signed
functional bounds. Write each bin value as n_held × (1 + delta_j).
For each signed conservative panel-box sum its minimum margin at delta=0
is m > 0, and its exact signed gradient by scalar bin is g.

First allow independent shifts with |delta_j| <= epsilon. Then require
the additional finite-bin balance sum(w_j delta_j)=0, with normalized
weights proportional to the exact full-bin integral of q squared.
This constraint accounts only for the scalar occupation of these six
reference bins, not for a measured or evolved physical population.
No kernel is evaluated on the gaps or on other q ranges, even when
the histogram weights include e.g. the unused part of a touched bin.

For each row, the worst change at epsilon=1 in the balanced box follows
from sorting g_j/w_j. Starting at delta_j=-1, transfer half the total
weight to the cheapest directions. This gives an exact extremizer and
a matching weighted-median dual certificate. An independent enumeration
of all sign assignments with one free pivot checks every optimum in
the archive. The minimum m/loss over all rows is the strict open
relative radius, capped at the positivity limit. The archived limiting
witness replays as exactly zero signed margin under that conservative
box; such a boundary is not admitted as a strictly preserved sign.

| Constraint over all three apertures | Exact radius, rounded |
|---|---:|
| Independent shifts | 2.29510738% |
| Shifts preserving the six-bin q² dq weighted occupation | 2.31206609% |

Number alone and all three moments give the same two radii. In both
boxes the first constraint reached is the D8 upper-aperture number
loss. Relative improvement from imposing the balance is small (about
0.739% over the independent radius, or 0.0170 percentage points).
An exact conservative margin or limiting witness in these paired
numeric ledgers is not a continuum error bound or a physical law.
The result neither covers the wider cold interval nor changes any
of the original integration or physical models.

From kinetics/ with the retained middle archives:

    export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
    d=2026-11-28; p=$(mktemp -d)
    for i in 1 2; do
      python -W error early_pole_native_d8_middle_checkpoint_pack.py unpack \
        "results/fine-d8-middle-weighted-node-ledger-mesh$i-$d.jsonl.gz" "$p/mesh$i" "$i"
    done
    gzip -dc "results/early-pole-native-d8-middle-weighted-only-$d.json.gz" > "$p/core.json"
    python -W error early_pole_native_d8_bin_redistribution.py results results "$p" "$p/core.json" \
      "results/early-pole-native-d8-affine-profile-region-$d.json" > "$p/result.json"
    gzip -dc "results/early-pole-native-d8-bin-redistribution-$d.json.gz" | cmp - "$p/result.json"
    python -W error -m unittest test_early_pole_native_d8_bin_redistribution_exact \
      test_early_pole_native_d8_bin_redistribution_archive
