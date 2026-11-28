# A positivity-preserving early-burst step for the common-event trial

The previous [convex explicit check](ONE_TO_TWO_ENTROPY_EVENT_SHORT_FLOW.md) verified only tΓ=10⁻⁴. At ten times that age, its ordinary trial exhausted its original stage-count guard after many step halvings; the initial unguarded BDF test also produced a rejected state at tΓ=0.001. Neither is a physical result. This separate finite-step pilot instead limits signed **event** rates before accepting a step.

Each outgoing direction gets an explicit budget. The common event inverse-rate cap is the smallest budget factor from every active scalar and fermion receiving bin. The forward-rate cap comes from available Pauli capacity in every active fermion bin. Gross bin demands are computed *before* limiting, so every contribution to a constrained bin gets scaled by no more than its budget. One multiplier per event preserves the paired number and deposited energy identities. Apply the capacity test at both stages of a convex RK2 step with no clipping of accepted states. This guarantees capacities in this test, but is not a proof of temporal stability, convergence, or negligible bias in a near-cancelling reaction.

At tΓ=0.001, three original grids and two clocks provide these 800-step results:

| Daughter shells | Empty-daughter scalar yield | ξ=0.99 seeded yield | Empty-daughter mean q |
| ---: | ---: | ---: | ---: |
| 100 | 0.2901223 | 1.1692452 × 10⁻⁵ | 0.00183719 |
| 150 | 0.3331067 | 1.1696937 × 10⁻⁵ | 0.00173068 |
| 180 | 0.3339402 | 1.1695519 × 10⁻⁵ | 0.00153408 |

The large early cold empty-daughter response is observed on all three grids, but there is still about a 13% number spread and the mean momentum shifts. Halving the timestep changes the generated numbers by at most 3.67 × 10⁻⁵ relative on these comparisons, far less than the spatial sensitivity. The ξ=0.99 seeded run remains mostly warm at this early age. The integrated gross scale removed by the limiter and the largest single-stage fractional cap are saved for each trace; on these steps the integrated fraction remains below 8 × 10⁻⁷. A small fraction relative to the gross scale does not prove a small error in the net! The test preserves number and independently re-closes the deposited energy; it does not establish a converged cold spectrum, complete burst, or an approved production solver.

From `kinetics/`:

    d=2026-11-28
    export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
    python -W error one_to_two_entropy_limited_receipt.py \
      "results/entropy-event-limited-traces-$d" |
      cmp - "results/one-to-two-entropy-limited-t001-$d.json"
    python -W error one_to_two_entropy_event_capacity_limiter.py 2 .99 800
    python -W error -m unittest test_one_to_two_entropy_event_capacity_limiter

The canonical reduction of raw and byte-verified gzip traces is identical, SHA-256 `8a29fec258558d27cec76daf83d4677b2b5acd8559d1c8db3d4726ae746ee900`.
