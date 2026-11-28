# Independent q-first dynamics confirm the early split-angle control

Evolve the [independent positive q/E geometry](ONE_TO_TWO_Q_FIRST_GEOMETRY.md) with the same receiving shells, fixed `ξ=.99` fermion seed and eventwise capacity-limited conservative step. Only the integration variables and quadrature change relative to the accepted [split-angle comparison](ONE_TO_TWO_ENTROPY_SPLIT_ANGLE.md). The finite laboratory age is tΓ=0.01. Require the exact pre-admitted geometry receipt on every run, compare 4000 and 8000 steps, and check the terminal quantum domain, daughter increment and energy ledger.

| q/E order per piece | Samples | Scalar number / T³ | Cold fraction (shell-mean q<.1) |
| ---: | ---: | ---: | ---: |
| 1 | 11,328 | 0.0001244757143 | 0.148824 |
| 2 | 45,598 | 0.0001251039893 | 0.152071 |
| 3 | 102,363 | 0.0001251082328 | 0.152100 |

Orders 2 and 3 and the separate split-240 result agree within 0.004% in generated number at this fixed receiving geometry. Halving the step moves each q/E value by less than 3.5 × 10⁻⁷ relative, and the capacity limiter removes zero gross energy under the recorded accounting on all six q/E traces. The highest-order q/E result remains about 2.05% of the original global-angle value. The same early discrepancy survives changing the integration coordinates and verifying the conservation checks. It does not establish spatial convergence, later saturation, a physical freeze-in yield or a cosmological spectrum.

All six exact raw traces are retained as gzip. Raw and packed reductions agree byte-for-byte, SHA-256 `f76752758c1d66a9354657d6c8d37b3196655235a1d2e586d86b836ae7568d82`.

From `kinetics/`:

    export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
    d=2026-11-28
    python -W error one_to_two_q_first_flow_receipt.py \
      "results/q-first-event-flow-$d" results \
      "results/one-to-two-entropy-angle-receipt-$d.json" --packed |
      cmp - "results/one-to-two-q-first-flow-$d.json"
    python -W error one_to_two_q_first_event_flow.py 3 8000
    python -W error -m unittest test_one_to_two_q_first_flow_receipt
