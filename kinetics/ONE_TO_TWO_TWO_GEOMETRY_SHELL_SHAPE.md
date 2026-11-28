# Matched scalar number is tighter than matched shell shape

Use the two independent early and later trajectories on the exact same 180 receiving shells. Reconstruct every terminal shell mass and normalize each vector by its own scalar number. Compare total variation (half the sum of absolute shell-share differences) and the worst cumulative share at any stored shell edge. The archived raw input hashes are checked against all three original receipts.

| Fixed-bath age | q/E2 vs split240 normalized scalar TV | Worst cumulative share difference | Within-geometry time-step TV |
| --- | ---: | ---: | ---: |
| tΓ=.01 | 0.1403% | 0.0167 percentage points | ≤3.19 × 10⁻⁷ |
| tΓ=.02 | 1.0136% | 0.3343 percentage points | ≤2.62 × 10⁻⁷ |

At the later age the generated number differs by only ~0.0403%, but the whole normalized shape differs by ~1.01% in TV. That distinction remains much larger than either observed time-step difference in this particular comparison. The largest cumulative difference is at the edge q≈0.0007573 at the later age. These are discrete fixed-grid comparisons of two numerical evaluations, not proof of a continuous spatial error bound, a physical distribution or a cosmological prediction.

From `kinetics/`:

    export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
    d=2026-11-28
    python -W error one_to_two_two_geometry_shell_shape.py \
      "results/q-first-event-flow-$d" "results/entropy-event-split-angle-$d" \
      "results/q-and-angle-late-traces-$d" "results/one-to-two-q-first-flow-$d.json" \
      "results/one-to-two-entropy-angle-receipt-$d.json" \
      "results/one-to-two-two-geometry-late-$d.json" |
      cmp - "results/one-to-two-two-geometry-shell-shape-$d.json"
    python -W error -m unittest test_one_to_two_two_geometry_shell_shape
