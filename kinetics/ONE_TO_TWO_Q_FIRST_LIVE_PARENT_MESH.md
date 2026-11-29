# Change the parent mesh only in the closed benchmark

Keep identical G180 scalar/donor geometry, levels, initial ξ=.99 and clock from the [closed G216 parent](ONE_TO_TWO_Q_FIRST_LIVE_PARENT_FLOW.md). Compare only the independently admitted mother G144 receiver. Its projected nodal FD reproduces the same initial event rates, though its parent integral has a distinct finite-grid bias. Both number invariants, total energy and sampled entropy are checked, using two matched time schedules.

| Parent shells | Scalar N/T³ at .01 | Scalar N/T³ at .02 |
|---:|---:|---:|
| 144 | .0001247010718 | .0036194211311 |
| 216 | .0001247010740 | .0035861391715 |

G144 is **0.9281%** higher at .02, while doubling the G144 time-step count changes its result by about (7.95×10^{-7}) relative. The parent discretization effect in this two-chart comparison is much smaller than the same-G180 closed versus held effect, but neither this nor the exact initial rates certify three-species spatial convergence. Both cases hold the daughter/scalar representation fixed and exclude refill, expansion and cosmological interpretation.

From `kinetics/`:

    export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
    d=2026-11-29
    python -W error one_to_two_q_first_parent_followup_receipt.py mesh \
      "results/q-first-parent-mesh-$d" "results/one-to-two-q-first-live-parent-flow-$d.json" --packed |
      cmp - "results/one-to-two-q-first-parent-mesh-$d.json"
    python -W error one_to_two_q_first_live_parent_mesh_flow.py 16000 \
      "results/one-to-two-q-first-live-parent-static-$d.json" /tmp/dm-parent144-resume 144
    python -W error -m unittest test_one_to_two_q_first_live_parent_mesh
