# Continuous azimuth against two complete original N34 panels

After the separate fixed-q check, apply the continuous azimuth
formula across all four scalar quadrature nodes in each of two complete
panels. These are the original before-crossing panel 2 and
after-crossing panel 227. Keep the previously acknowledged q4,
cosine-8 and charged-radial-8 rules and the same histogram occupation,
pole and support on every node. The archived comparator is the
independent reflected stock spinor calculation with output azimuth 34.

| Exact original panel | Maximum scalar/number/centered ledger difference | Maximum charged ledger difference |
|---|---:|---:|
| 2 (before crossing) | 4.452 × 10⁻¹⁵ | 4.956 × 10⁻¹⁵ |
| 227 (after crossing) | 4.398 × 10⁻¹² | 4.399 × 10⁻¹² |

The differences include floating arithmetic and the change in angular
evaluator. They verify only those two completed panels at fixed outer
rules, not a whole-bridge or physical result. The original stock and
N34 runs continue unchanged. The verified exact-arithmetic positive
N34 bound concerns only azimuth output truncation; it does not certify
the finite scalar, cosine or charged radial axes.

From kinetics/:

    export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
    python -W error -m unittest test_finite_mass_qed_native_transfer_continuous_azimuth_panel
    for j in 2 227; do
      python -W error finite_mass_qed_native_transfer_continuous_azimuth_panel.py results "$j" |
        cmp - "results/native-fine-transfer-continuous-azimuth-panel-$j-2026-11-28.json"
    done
