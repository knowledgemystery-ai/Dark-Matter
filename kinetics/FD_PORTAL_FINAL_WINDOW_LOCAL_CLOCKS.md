# The late local fixed-energy collision rates form a complex pair

Take each saved state on the finite 47.67–10.70 MeV combined FD history. At fixed total energy, independently perturb the dark number and energy densities, invert the dark bath and visible energy, and differentiate only the collision RHS. The rates reported here are eigenvalues of the negative collision Jacobian divided by H; they do not include the explicit expansion drift or transport of perturbations between times.

Contrary to the two-real-rate assumption appropriate to earlier near-equilibrium comparisons, the 33 tested late finite states give a complex conjugate pair with positive real part. At the start the pair is 2.7396e-4 ± 5.4239e-5 i; at the end it is 3.2590e-6 ± 9.3558e-7 i. The normalized discriminant is strictly negative at every selected point: the off-diagonal product is negative and dominates the squared diagonal difference in the discriminant. Two FD phase-space orders and two centered differentiation steps resolve both complex entries, with relative differences at most 1.18e-6.

The positive isothermal number derivative gives a different rate: it holds both bath temperatures fixed rather than holding energy fixed and allowing heat to feed back. The integrated real part along this clock interval is 9.231e-5, versus a positive log-count drift of 5.495e-4. These are different quantities. The imaginary part is not evidence for oscillations of the actual expanding trajectory. Even the integral of a local eigenvalue is not a time-ordered perturbation propagator, because the matrix basis and rates change.

```sh
cd kinetics
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python -W error fd_portal_final_window_local_clocks.py \
 eos-range.dat results/fd-portal-final-window-gross-number-2026-11-29.json
```

Use the exact normalized authors' EOS. This is a local collision test in the vacuum charged-lepton model, not a physical freeze-out or relic-density criterion.
