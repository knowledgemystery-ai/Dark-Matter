# Exact scalar-only donor cross on the completed D8 middle band

At q=[5,8] × 10⁻⁶ keep each D2, D4 or D8 charged kernel and its
own exact panel geometry fixed. Remove and then restore only the
explicit scalar factors from a chosen archived scalar occupation,
on the unchanged common scalar histogram edges. The rate with a
crossed donor does not evolve any state or replace a charged kernel.
In particular it is not a causal attribution of pole, residue,
Pauli distributions, or background evolution.

For a given moment take both orders of donor/kernel replacement
between D4 and D8. Average the two log contrasts from changing
only the donor, and separately the two log contrasts from changing
only the kernel. The two parts sum to the native log ratio. This
avoids privileging one held kernel in the algebraic split.

| Middle ledger | Native D8/D4 forward / inverse | Scalar factor forward / inverse | Explicit scalar share of native log change |
|---|---:|---:|---:|
| Number | 0.22825178 / 0.20108819 | 1.04301984 / 1.04302153 | −2.85115% / −2.62603% |
| Scalar energy | 0.22720018 / 0.20016174 | 1.04301984 / 1.04302153 | −2.84226% / −2.61849% |
| Centered scalar energy | 0.23017259 / 0.20288386 | 1.04303933 / 1.04304172 | −2.86869% / −2.64188% |

Since native ratios are less than one, the negative shares mean the
middle explicit factor partly **offsets**, not causes, the fall. On
the previously accepted central [3,5] × 10⁻⁶ number comparison it
instead slightly strengthens the fall: central factors are
0.99210131 (forward) and 0.99221448 (inverse). Both signs of this
cross-band contrast hold on both complete paired quadratures. Under
the middle donor exchange the largest observed spread is 1.306 × 10⁻¹³.
The wholly raw, scalar-factors-removed middle ratios, separately
from the crossed kernel factors, are 0.22572143 and 0.19967315
for number. No conclusion is extended to the raw upper or missing
bands, to continuum error, or to a physical occupancy.

From kinetics/, use the verified middle archives and committed
central contrast:

    export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
    d=2026-11-28
    p=$(mktemp -d)
    for m in 1 2; do
      python -W error early_pole_native_d8_middle_checkpoint_pack.py unpack         "results/fine-d8-middle-weighted-node-ledger-mesh$m-$d.jsonl.gz" "$p/mesh$m" "$m"
    done
    gzip -dc "results/early-pole-native-d8-middle-weighted-only-$d.json.gz" >"$p/middle.json"
    python -W error early_pole_native_d8_middle_scalar_cross.py results "$p" "$p/middle.json" |
      cmp - "results/early-pole-native-d8-middle-scalar-cross-$d.json"
    python -W error -m unittest test_early_pole_native_d8_middle_scalar_cross
