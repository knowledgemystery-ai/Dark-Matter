# An exact linear clock with the daughter held at its initial FD profile

The [direct q/E source and response probe](ONE_TO_TWO_Q_FIRST_FROZEN_SEED.md) gives the spontaneous source `S(q)` and the signed stimulated-minus-inverse coefficient `λ(q)` at the initial FD daughter profile. If that daughter is instead **held fixed externally**, every exact continuum scalar momentum evolves independently:

    d f(q) / d(tΓ) = S(q) + λ(q) f(q)
    f(q,0) = 0
    f(q,tΓ) = S(q) (tΓ) expm1(λ(q) (tΓ)) / (λ(q) (tΓ))

The quotient is one at zero. The retained parent cutoff and normalization are unchanged. Compute the inner energy integral and compare the signed coefficient to its independent analytic primitive. Integrate exact scalar momentum in log space using two independent outer schemes, fixed Gauss–Legendre and adaptive vector quadrature; the archived scaled difference is 8.2e−14 (not an error bound on the physical model). The initial source at q < .001 independently agrees with the original adaptive source.

| Clock | Frozen-daughter number / T³ | Number fraction q < .003 |
|---:|---:|---:|
| .005 | .0000588904 | 0.527% |
| .01 | .0001421453 | 17.56% |
| .01325 | .0007659483 | 79.72% |
| .016375 | .0146322244 | 98.69% |
| .02 | .5974228268 | 99.961% |

At .02 the [evolving-daughter G180 q/E result](ONE_TO_TWO_TWO_GEOMETRY_LATE.md) is .0065972749, about 91 times smaller. This contrast is **not** a clean measurement of fermion feedback: the frozen continuum control also removes the receiving-grid approximation. The frozen daughter is an external reservoir, so the paired number and energy budgets of the evolving system are deliberately not closed. In particular the .597 value is not a converged physical yield, a general upper bound, or evidence of saturation. The comparison motivates a crossed finite-grid control with the same q/E nodes, shell projection and time steps.

From `kinetics/`:

    export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
    python -W error one_to_two_q_first_continuum_frozen_clock.py |
      cmp - results/one-to-two-q-first-continuum-frozen-clock-2026-11-29.json
    python -W error -m unittest test_one_to_two_q_first_continuum_frozen_clock
