# Pressure-increment sensitivity of the four-moment fit

Use the exact before and after shapes from the [four-moment closure](FD_PORTAL_REDSHIFT_PRESSURE_CLOSURE.md). Keep the before shape, number increment, kinetic-energy increment and squared-speed numerator increment fixed. Perturb only the pressure increment in the after fit by ±0.1% or ±1% of its exact projected value. The fit remains positive and ultraviolet normalizable; its physical constraints are rechecked after every perturbation.

With exact inputs, the four-moment shape predicts 1.05869 times the projected smooth-tail kinetic increment. A pressure increment 1% higher gives 0.73121 times the reference; 1% lower gives 1.38526 times the reference. The derivative of this ratio with respect to the fractional pressure-increment change is −32.7027. It agrees with the symmetric 0.1% test on both quadratures. The calculation uses the inverse of the analytic moment covariance and independently refits the perturbed endpoints, rather than reading sensitivity from a basis-dependent condition number alone.

The percentages here perturb a **small pressure increment**, not the total pressure. The target is likewise a small **increment** in the tail, not its total energy. This is a controlled sensitivity test of one particular positive closure and held observable, not observational uncertainty or a physical dark-matter forecast.

```sh
cd kinetics
OPENBLAS_NUM_THREADS=1 python -W error fd_portal_redshift_four_moment_input_sensitivity.py \
  results/fd-portal-redshift-four-moment-shape-2026-11-29.json \
  results/fd-portal-post-transition-direct-2026-11-29.json
```
