# Three parent receivers at the same closed G180 daughter clock

Add the independently admitted 96-shell mother chart to the [144/216 comparison](ONE_TO_TWO_Q_FIRST_LIVE_PARENT_MESH.md). Both daughter charts, ξ=.99, event nodes, width convention and parent dynamics are unchanged. Match the 8,000/16,000 time schedules and reclose both whole closed counts and total energy.

| Parent shells | Scalar N/T³ at .01 | Scalar N/T³ at .02 |
|---:|---:|---:|
| 96 | .0001247001133 | .0036296828139 |
| 144 | .0001247010718 | .0036194211311 |
| 216 | .0001247010740 | .0035861391715 |

The late spread is about 1.21% using G216 as reference. The 96→144 change is −0.283%, smaller than the 144→216 change of −0.920%, despite both shell-count ratios being 1.5. This is **not** a usable asymptotic convergence order or an error bound extrapolated to continuous parent momenta. The time-step effect at G96 is only (7.93×10^{-7}) relative. The strong same-G180 parent feedback found earlier exceeds these tested mother mesh shifts, but the distinct daughter-resolution uncertainty remains open.

From `kinetics/`:

    export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
    d=2026-11-29
    python -W error one_to_two_q_first_parent_mesh_ladder.py \
      "results/q-first-parent96-$d" "results/one-to-two-q-first-live-parent-flow-$d.json" \
      "results/one-to-two-q-first-parent-mesh-$d.json" --packed |
      cmp - "results/one-to-two-q-first-parent-mesh-ladder-$d.json"
    python -W error one_to_two_q_first_live_parent_mesh_flow.py 16000 \
      "results/one-to-two-q-first-live-parent-static-$d.json" /tmp/dm-parent96-resume 96
    python -W error -m unittest test_one_to_two_q_first_parent_mesh_ladder
