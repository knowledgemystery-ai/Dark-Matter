# Three heavy azimuth samples, evaluated on a 34-point output rule

At fixed scalar q, charged energy and cosine, the frozen transverse
two-arm spin numerator is a degree-two polynomial after clearing its
two azimuth propagators. Use three reflected heavy real-Pauli
evaluations at the six-point midpoint rule to determine the polynomial.
Reapply the propagators at all 17 reflected nodes of the 34-point
output rule and return their mean. This reduces expensive spin
evaluations, not the output azimuth resolution. The exact-arithmetic
azimuth truncation of that output rule is covered by the previously
proved quadratic envelope; floating interpolation is checked separately.

The tested scope is six fixed midpoints from the original 234 exact
panels: largest absolute drift of each transfer sign (2 and 227),
both endpoints (0 and 233), and immediate crossing neighbors
(153 and 154). The stock comparison uses the original reflected
spinor evaluation at all 17 heavy nodes of the same output rule, and
requires the same support and cosine geometry. Frozen tolerance is
3 × 10⁻¹⁰ on each gross channel and on the net relative to the
greater gross contribution. This is not a full-integral convergence test.

The timing control at panel 227 compares the candidate to the **same**
real-Pauli implementation at all 17 heavy nodes, with three interleaved
observations each. This separates spin representation from interpolation.
The median for the ordinary real-Pauli rule was about 1.36 s and for
the candidate about 0.37 s on this cloud host. These are stopwatch
observations on one midpoint, not a promised speedup for the full bridge.
The ordinary full stock refinement keeps running unchanged.

The candidate sharding script defaults to no work until a plan generator
validates all six receipts. Its records are explicitly tagged as
candidate, never reusing the original stock filenames or admission
receipt. No full candidate is admitted by this note. A local comparison
tool can use selected complete stock rows on identical outer rules to
measure the combined effect of the evaluator and the azimuth order
24→34, but it cannot infer anything from uncompleted stock rows.

Replay from kinetics/ with the archived exact results:

    export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
    python -W error finite_mass_qed_native_transfer_three_azimuth_receipt.py results results --with-edges
    python -W error finite_mass_qed_native_transfer_three_azimuth_checkpoint.py results results 2 8
    python -W error -m unittest test_finite_mass_qed_native_transfer_three_azimuth_receipt

Optional independent recalculation of the same control fixed points:

    python -W error finite_mass_qed_native_transfer_three_azimuth_canary.py results 2
    python -W error finite_mass_qed_native_transfer_three_azimuth_canary.py results 227
    for j in 0 153 154 233; do
      python -W error finite_mass_qed_native_transfer_three_azimuth_edge_probe.py results "$j"
    done
    python -W error finite_mass_qed_native_transfer_three_azimuth_timing.py results 227

Timing fields are observational and need not repeat byte-for-byte.
