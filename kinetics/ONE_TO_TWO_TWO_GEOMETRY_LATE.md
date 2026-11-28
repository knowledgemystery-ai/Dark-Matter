# A cold response appears at a later finite clock in two numerical geometries

The [independent q/E and split-angle runs](ONE_TO_TWO_Q_FIRST_FLOW.md) agree on the low scalar amount at tΓ=.01 in the near-equal-temperature ξ=.99 test. Retain both original physical conditions and exact admitted geometries (180 receiving shells), and compare at the predetermined later time tΓ=.02 using 8,000 and 16,000 time steps for each. The hypotheses are different: a numerical method can reject an early burst without excluding a later one.

| Event geometry | Generated scalar number / T³ at .02 | Share in shell means q<.1 |
| --- | ---: | ---: |
| Direct q/E order 2 | .0065972749 | 96.8126% |
| Split 240 angle | .0065999337 | 96.8139% |

The two numbers differ by ~0.0403%; halving the step changes each by ~1.28 × 10⁻⁶ relative. Both are around 52.7 times their own earlier tΓ=.01 values, and the cold fraction goes from ~15% to ~97%. This is a later **finite response on the same receiving grid**. It is not timing a physical transition, proving receiving-grid convergence or saturation, or predicting a cosmological abundance. The old receiving-bin operator on its original finest global-angle grid gives .01159451 at .02, also archived for orientation; that changes more than the quadrature alone and is not the independent-geometry comparison.

Both exact archived paths passed their paired number, independent deposited-energy and Pauli tests. The raw and restored compressed reductions match byte-for-byte, SHA-256 `20e6b972dedeb4f20ad33043465a167cb62b8164fe3bf4ff5947f6fcde250fa9`.

From `kinetics/`:

    export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
    d=2026-11-28
    python -W error one_to_two_two_geometry_later_receipt.py \
      "results/q-and-angle-late-traces-$d" \
      "results/fixed-bath-partial-burst-traces-$d" \
      "results/one-to-two-q-first-flow-$d.json" \
      "results/one-to-two-entropy-angle-receipt-$d.json" results --packed |
      cmp - "results/one-to-two-two-geometry-late-$d.json"
    python -W error one_to_two_two_geometry_later_flow.py qE2 16000
    python -W error -m unittest test_one_to_two_two_geometry_later_receipt
