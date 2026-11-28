# Resolve a finite eight-control clock-area comparison

The [two-sided clock problem](FD_PORTAL_ENTROPY_SIDED_CLOCK_BUDGET.md) charged the area of a suppression in expansion clock (x). Keep its held path, carried two-dimensional tangent, perturbation metric and endpoints. Divide each of the four existing quadrature windows into two equal subintervals; do not cross the original EOS knot. For each of the resulting eight intervals permit a constant suppression (0le d_ile1) of the excess visible heat-capacity rate and minimize (sum_i Delta x_i d_i). The independently integrated excess matrices must still match their two archived side totals. The calculation uses the same rate and tangent throughout, not a different EOS or new trajectory.

Write (D=H+sum_i R_i) for the ordinary endpoint Gram change. The strict candidate check tests all directions via the maximum eigenvalue of (D-sum_i d_iR_i), in the initial-metric normalized frame. Any feasible suppression satisfies each necessary linear inequality
(v^	op(sum_i d_iR_i)v ge v^	op Dv).
Use a finite set of these constraints to lower-bound the area, adding the current most positive candidate direction if needed. Any nonnegative combination of these constraints gives a lower bound after accounting for each (d_ile1). A candidate repaired toward the completely suppressed, strictly contracting reference provides the opposite bound. Report both costs, not an unqualified optimizer value. This is a finite eight-knob certificate only, not an optimum over arbitrary time profiles or evidence about physical stability.

```bash
cd kinetics
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python -W error -m unittest test_fd_portal_entropy_segmented_clock_budget
d=2026-11-28
python -W error fd_portal_entropy_segmented_clock_budget.py "$EOS" results |
  cmp - "results/fd-portal-entropy-segmented-clock-budget-$d.json"
```

## Completed finite comparison

The certified cost is approximately (1.54835355	imes10^{-5}) in both numerical settings, only **0.194% lower** than the earlier two-side hot-only optimum. This finite refinement primarily saturates the last hot subinterval before the knot and suppresses the preceding hot subinterval by about 23.87%; other suppressions are below (3	imes10^{-10}) and serve only the strict numerical feasibility repair. The lower/upper bracket width is below (6.59	imes10^{-14}) in clock units. An improvement of this finite model does not prove that the continuous-time optimum is close, or that a realistic EOS can alter this term in isolation.
