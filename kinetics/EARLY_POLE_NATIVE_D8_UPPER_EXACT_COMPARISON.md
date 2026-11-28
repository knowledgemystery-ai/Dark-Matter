# Compare the admitted D8 upper aperture against exactly matched older charts

This is a downstream comparison only. First run the complete [frozen D8 reduction](EARLY_POLE_NATIVE_D8_UPPER_PLANNED_REAL_RUN.md) on both exact meshes. It must accept all 38 panels, the separate raw affine/energy bookkeeping and the preregistered componentwise spread. Next replay the [older D2/D4 exact upper reference](EARLY_POLE_NATIVE_D8_UPPER_EXACT_D2D4_REFERENCE.md) on those exact same lower and upper bounds.

For each moment report the observed interval for D4/D2 and D8/D4, using independent maxima and minima from the two meshes on numerator and denominator. Do this separately for raw kernels and for native scalar-weighted values. This does not give D8 coverage relative to its unknown full cold span. The central weighted run is a separate stock result and is not substituted for any row in this aperture.

```bash
cd kinetics
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python -W error -m unittest test_early_pole_native_d8_upper_exact_comparison
python -W error early_pole_native_d8_upper_exact_comparison.py results "$COMPLETE_UPPER_SCRATCH"
```

## Completed upper-band comparison

| Number coefficient | Raw D4/D2 | Raw D8/D4 | Native weighted D8/D4 |
|---|---:|---:|---:|
| Gross forward | 0.104413 | 0.285093 | 0.298780 |
| Gross inverse | 0.0860213 | 0.257330 | 0.269496 |

For this same aperture, the next refinement still reduces both gross rates. The two successive raw ratios are different and do not establish spatial convergence. The D8 aggregate describes only the selected upper support, not the fraction of a full D8 cold total. The original exact frozen reducer used the real-Pauli method already checked on two separate upper controls; the central stock implementation and its receipt are independent.
