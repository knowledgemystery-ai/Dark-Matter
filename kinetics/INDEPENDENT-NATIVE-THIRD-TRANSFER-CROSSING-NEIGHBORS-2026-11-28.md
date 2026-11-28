# Third-chart transfer-sign checks immediately around the crossing

Use native third coarse panel 222 and its exact next neighbor 223,
which share the only crossing cut at q=0.0021358719432494526.
Their fixed midpoints are each independently checked, without taking
a rate from the unpaired coarse archive. The kinematic sign is that
of q² + m² − w² on the stored binary inputs, evaluated as an exact
rational expression. Dividing that difference by E+w avoids the
cancellation of subtracting E−w directly in binary64 arithmetic.

The midpoint just before the cut has transfer energy about
−6.62740748 × 10⁻⁸. The one just after is only
+3.61992287 × 10⁻¹⁰. The naive subtraction and rational numerator
agree on both signs; its relative difference is larger at the
closer point (2.63 × 10⁻¹⁰). This is a local check on the recorded
inputs, not a bound on the continuously computed pole.

On these same fixed q points the full reflected stock spinor azimuth
34 and the three-heavy-evaluation candidate with output 34
match both gross channels to 1.78 × 10⁻¹⁵ or better, with identical
support. The paired third integral has not been run or admitted by
this note. No full, spatial or physical charge-transfer claim.

From kinetics/:

    export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
    for q in 222 223; do
      python -W error finite_mass_qed_native_third_transfer_crossing_neighbors.py results/third-transfer-bridge-0.jsonl.gz "$q" |
        cmp - "results/native-third-crossing-neighbor-p$q-2026-11-28.json"
    done
    python -W error -m unittest test_finite_mass_qed_native_third_transfer_crossing_neighbors
