# Fixed clock-cost test: finite variation versus shared margin

Use exactly the same two normalized 2×2 held matrices and one
common eight-control vector at each prescribed cap. The total clock
area ceiling stays at the stricter previous value,
1.5485083831599013 × 10⁻⁵, not a per-cap retuned cost. Each lower
margin is provided by one strictly checked rational feasible vector
shared by both numerical views. Each upper margin comes from a
separate rational weak-dual bound, with all exact input and shape
restrictions unchanged.

| Adjacent variation cap | Certified shared normalized margin |
|---:|---:|
| 11.21 | [3.3911849512, 3.3916959035] × 10⁻⁸ |
| 12 | [4.8009909698, 4.8010420827] × 10⁻⁷ |
| 14 | [1.0452858244, 1.0452909357] × 10⁻⁶ |
| 16 | [1.6104725318, 1.6104776431] × 10⁻⁶ |

All interval displays are widened by rounding. Near the minimum
previously measured adjacent cap, the robust common margin is much
smaller. Raising the cap from 11.21 to 16 increases it by roughly
47 times without changing the clock-area budget in this finite test.
These are four solved comparisons, not fitted continuous curves
or sensitivity bounds on the physical equations. The endpoint at
16 reproduces the previously independently checked joint margin.

From kinetics/:

    export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
    python -W error fd_portal_entropy_joint_margin_cap_curve.py results |
      cmp - results/fd-portal-entropy-joint-margin-cap-curve-2026-11-28.json
    python -W error -m unittest test_fd_portal_entropy_joint_margin_cap_curve
