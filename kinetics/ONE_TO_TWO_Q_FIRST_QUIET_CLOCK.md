# Diagnose later cold amplification on the same q-first geometry

The [two-geometry run](ONE_TO_TWO_TWO_GEOMETRY_LATE.md) gives a later cold response in the fixed-bath ξ=.99 case. To test whether the response relies on the stimulated term, keep the q/E2 generator, conservative event step, fixed initial fermion seed and source weights unchanged. Only replace the forward Bose factor (1+fφ) by unity; retain the full inverse reaction and Pauli factor. This is an artificial diagnostic, **not** a second detailed-balanced physical reaction model.

At dimensionless time (tΓ=.01), the full and no-stimulation runs differ by only 1.126× in generated number, although the full run already has 3.373× as much cold material. At (tΓ=.02), the no-stimulation run gives (N/T^3=0.0002168880), with 4.057% of that number in shells whose mean (q<0.1). The matched full result is (0.0065972749), with 96.813% in those shells. The ratios are 30.418× in overall number and 725.91× in cold absolute number. The two no-stimulation timestep runs agree to below (8×10^{-10}) relative in overall number at both recorded clocks. The independent time-step comparison for the full run is in the linked result.

The terminal quantum bounds, daughter count increment and independent energy budget are checked for both time steps. This comparison does not establish receiving-shell convergence, a late saturated population or a physical abundance.

From `kinetics/`:

    export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
    d=2026-11-28
    python -W error one_to_two_q_first_quiet_receipt.py \
      "results/q-first-quiet-traces-$d" "results/one-to-two-q-first-flow-$d.json" \
      "results/one-to-two-two-geometry-late-$d.json" \
      "results/q-first-geometry-g2-order2-$d.json" |
      cmp - "results/one-to-two-q-first-quiet-$d.json"
    python -W error one_to_two_q_first_quiet_clock.py 8000
    python -W error -m unittest test_one_to_two_q_first_quiet_receipt
