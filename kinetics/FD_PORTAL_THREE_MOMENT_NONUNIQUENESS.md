# Positive spectra can share three moments and still differ in tail and inverse rate

At the 10.7 MeV visible endpoint of the collision-off chart, take the freely redshifted fermion occupation `f₀`. Use the same seven positive smooth windows `wⱼ(q)` as the [first-order spectral calculation](FD_PORTAL_REDSHIFT_FIRST_ORDER_SPECTRUM.md). They sum to one. Construct
`f±(q) = f₀(q) ± 0.2 f₀(q)(1 − f₀(q)) Σⱼ cⱼ wⱼ(q)`.

With `|cⱼ| ≤ 1`, both occupations stay between zero and one at every momentum. A matrix built from the window contributions to number, kinetic energy, and count-weighted squared speed constrains the coefficients. Choose them in its null space, so the three moments agree before and after the shape change.

One direction is the projected gradient of the smooth kinetic tail window above q=8. It puts the two shapes at ±3.342% in that tail relative to the center, despite unchanged integrated moments. The other direction maximizes the symmetric change in inverse energy transfer over the same coefficient box. Because the inverse rate contains a product of two dark occupations, the response is quadratic. Its symmetric difference cancels the quadratic term exactly, so the bounded optimization uses a linear objective. The two extremal shapes differ by 0.1464% in inverse energy rate. This is an explicit counterexample to determining the rate from the three moments, not an estimate of the error of every moment closure.

The separation is not a universal upper bound even within this fixed model. Repeating the construction on the same held chart gives:

| Visible temperature | Tail contrast of each signed witness relative to center | Difference between optimized inverse-energy rates, relative to the lower one |
| --- | ---: | ---: |
| 35 MeV | ±4.526% | 3.646% |
| 24 MeV | ±4.084% | 1.287% |
| 15 MeV | ±3.638% | 0.380% |
| 10.7 MeV | ±3.342% | 0.146% |

Independent phase-space rules agree on the directed rates to better than 2e-7 relative; independent momentum rules retain all three target moments within the stated 4e-12 relative test. The perturbations are deliberate mathematical witnesses at fixed visible temperature, not solutions of the expanding transport equations or observations of dark matter.

```sh
cd kinetics
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python -W error fd_portal_three_moment_nonuniqueness.py \
 eos-range.dat results/fd-portal-post-transition-direct-2026-11-29.json
```

Use `--target 0.035`, `--target 0.024`, or `--target 0.015` to reproduce the other exact receipts.

The construction complements the [three-moment shape fit](FD_PORTAL_REDSHIFT_THREE_MOMENT_SHAPE.md), which improves one held tail diagnostic without guaranteeing the entire spectrum.
