# The exact lowest D8 aperture: a passed canary and a separate launch

The [complete 3–15 comparison](EARLY_POLE_NATIVE_D8_LAST_UPPER_GAP_COMPLETE.md)
does not include [1,3] × 10⁻⁶. The same held D2/D4 interval has
already been calculated with explicit child integration. The D8
lowest project now fixes the original chart and a single additional
q=3e-6 split of the native panel [2.9044118314725384e-6,
3.0709142520886205e-6]. The new support is exactly 36 panels in
four occupied bins, producing 144 and 288 original radial records.

The separate coarse control uses original, untouched panel 18
(q from 1.9241123025061313e-6 to 2.020124027897063e-6). Its one
stock row and four independently computed real-Pauli nodes agree
in all nine components to a maximum relative difference
3.3306690738754696e-15, below the frozen 2e-12 threshold. The
exact raw records are retained and replayed. An exact fine mesh
cell is not inferred from this coarse control.

The independently admitted two lower workers have been launched
from the frozen plan. Only the matching coarse controls can be
seeded; the fine inputs are newly evaluated. Do not report a
whole lower result until both complete original archives and
their exact receipts independently reproduce and pass the
unchanged 6e-5 weighted and raw panel/aggregate comparison.
There is no result yet about lower D8 net sign, a join covering
[1,15] × 10⁻⁶, or a physical distribution.

From kinetics/ with the original accepted reference data:

    export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
    d=2026-11-28; p=$(mktemp -d); work=$(mktemp -d)
    plan="results/early-pole-native-d8-lowest-geometry-plan-$d.json"
    prior="results/early-pole-native-d8-complete-upper-union-$d.json"
    c="results/early-pole-native-d8-lowest-coarse-canary-$d.json"
    cp "results/d8-lowest-coarse-canary-nodes-$d/"*json* "$p/"
    python -W error early_pole_native_d8_lowest_geometry_plan.py results |cmp - "$plan"
    python -W error early_pole_native_d8_lowest_coarse_canary.py results "$plan" "$prior" "$p" |
      cmp - "$c"
    python -W error early_pole_native_d8_lowest_weighted_run.py \
      results "$plan" "$prior" "$p" "$c" "$work" admit |
      cmp - "results/early-pole-native-d8-lowest-actual-admission-$d.json"
    python -W error -m unittest test_early_pole_native_d8_lowest_pack

The separate worker subcommands are mesh1 and mesh2 with those
same arguments. Pack/unpack require complete native lower meshes
before an exact independent finish replay. Keep all other held
ledgers and the third transfer jobs unchanged.
