# Direct-event rate budgets on two saved fixed-bath states

This is an **instantaneous** diagnostic on the archived ξ=.99 states at `tΓ=.01` and `.02`. It does not integrate rates across that interval or fit a growth exponent. Both direct q/E and split-angle event geometries use the same 180 receiving shells. The classification uses each event's direct scalar momentum, not the mean momentum of receiving shells. The latter distinction matters near `q=.001`.

For parent occupation `a`, daughter fermion occupation `c`, boson occupation `b` and positive quadrature weight `w`, the three rates are `w*a*(1-c)`, `w*a*(1-c)*b`, and `w*(1-a)*c*b`. The third is subtracted. The stable expression `w*(a*(1-c)+(a-c)*b)` agrees with the native event implementation and the separated terms to less than `4e-15` of local gross. The receipt authenticates each terminal state independently and checks signed reclosure across direct-q bands.

| Clock | Total net, q/E | Total net, split angle | Net / gross, q/E | Net / gross, split angle |
|---|---:|---:|---:|---:|
| .01 | .0192319 | .0192332 | 3.4653% | 3.4652% |
| .02 | .904317 | .903661 | 0.25630% | 0.25590% |

By `.02`, stimulated and inverse rates are about 177 and 176 in both geometries. Inverse nearly cancels gross stimulation, although signed instantaneous net production is still positive. At the late state `q<.003` accounts for about 98.76% of net in both geometries. The `q<.001` subrange alone gives .51260 and .51686, a larger relative split than the total net. These facts distinguish large gross stimulation from net accumulation and show why neither the gross term nor agreement in total implies numerical convergence or saturation. Compare the [matched no-stimulation diagnostic](ONE_TO_TWO_Q_FIRST_QUIET_CLOCK.md) for a finite-trajectory intervention rather than a rate decomposition.

From `kinetics/`:

    export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
    python -W error one_to_two_fixed_bath_late_rate_budget.py results |
      cmp - results/one-to-two-fixed-bath-late-rate-budget-2026-11-28.json
    python -W error -m unittest test_one_to_two_fixed_bath_late_rate_budget
