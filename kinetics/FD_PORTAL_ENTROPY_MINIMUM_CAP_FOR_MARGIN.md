# A minimum adjacent-variation cap for a fixed area and margin

At the exact archived area ceiling, prescribe the additive shared
normalized margin 1e-6. Each nonnegative-direction weak-dual upper
line of the earlier finite envelope must reach the target before
that target can be feasible. Their most restrictive crossing gives
a necessary lower cap. A convex combination of two neighboring
strict feasible profile vectors gives a sufficient cap. Evaluate the
true exact area, adjacent variations and strict negative-definiteness
of both interpolated held matrices again.

The minimum cap is in **[13.839731068335166, 13.839749157932555]**,
with exact width about 1.81e-5. This augments the prior separated
results that cap 12 cannot reach the target at the old area
ceiling and cap 14 can. Other margins may be evaluated only when
strictly bracketed by the archived domain endpoints.

This is an inversion of the same finite eight-control, two-matrix
problem, not a requirement on any physical clock, EOS,
measured error, or continuum evolution.

From kinetics/:

    python -W error fd_portal_entropy_minimum_cap_for_margin.py results |
      cmp - results/fd-portal-entropy-minimum-cap-for-margin-2026-11-28.json
    python -W error -m unittest test_fd_portal_entropy_minimum_cap_for_margin
