# Reference thermal states for two finite scalar masses

For the same held-parent ODE and active dual-daughter shells, use the actual scalar and fermion energies, temperature of the parent bath, and opposite chemical potentials μ_φ+μ_D=0. Solve the only paired-number constraint on the connected receiving chart with inactive shells left at their exact initial values. Verify every admitted thermal event against the signed-gross ratio and compute the initial and late free-energy gaps independently from explicit quantum relative entropy. This is a stationary reference, not evidence that the finite trajectory has reached it.

| Scalar μ/M | Gibbs μ_φ/T | Gibbs scalar N/T³ | Gibbs mean q/T | Late mean q/T | Initial free-energy gap dissipated |
| --- | ---: | ---: | ---: | ---: | ---: |
| .001 | −.20689 | .085185 | 2.4022 | .006118 | .916% |
| .05 | −.20265 | .083512 | 2.3333 | .23826 | .729% |

The heavier scalar is much warmer than the light scalar in the retained runs, but is not thermally equilibrated: its mean momentum is about one tenth of its Gibbs value. The larger mass does not make the short-time shape a thermal spectrum. The two free-energy gap computations agree within 7×10⁻¹⁴ absolute and thermal event cancellation holds below 4×10⁻¹⁵ relative.

An independent continuum paired-number calculation with no restrictions to active receiving cells gives μ_φ/T≈−.22266 and N/T³≈.092316 for both masses. The numerical quadrature extends to p/T=80, where the omitted thermal number tails are negligible at the reported accuracy. The candidate is below the scalar rest energy and needs no zero-mode condensate to satisfy this particular count constraint. The active chart and continuum are different numerical problems, with stationary scalar counts differing by about 8–10%. These tests do not establish asymptotic accessibility, convergence of an evolved distribution, or a physical abundance.

Reproduce via `python -W error kinetics/one_to_two_both_massive_gibbs.py kinetics/results`. The receipt pins both original fine-time evolved states.
