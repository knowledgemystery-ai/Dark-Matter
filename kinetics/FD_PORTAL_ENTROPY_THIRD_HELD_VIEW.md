# An actual third held integration corroborates the finite clock bracket

The first two finite numerical integrations shared the same narrow
window, eight controls, table and physical reference operators.
Recompute the normalized matrix forms once with a finer third
discretization: 10 tangent samples on each original segment,
thermodynamic difference step 1e-5, and 9-point local Gauss
integration on each of the eight held intervals. This changes
numerical settings, not the table, window or source operators.

The earlier whole and sided component gates remain unchanged.
The maximum spectral distance between an individual normalized
form in the new and either old views is 7.572e-10. Retest the same
old cap-14, cap-16, and near-minimum profiles without changing
any control or budget. All pass their original common target
1e-6 by exact rational principal minors. For the near-minimum
profile, the original margins above that target were about
3.00e-12 and 1.52e-10; the new view gives about 2.65e-10.

Adding a third constraint cannot improve the minimum cap, so
the previous necessary two-view lower bound still applies.
Its exact sufficient two-view witness also passes the new
constraint. Consequently the same interval
[13.839731068335166,13.839749157932555] brackets the optimum for
the three stored numerical views, with no mixture or retuning.
These observations are not a bound on the unknown continuum
integration error, other shapes, or physical evolution.

From kinetics/ set eos to the exact previously verified input
table. The complete new numerical integration is required;
a saved matrix test alone is not a substitute:

    export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
    d=2026-11-28
    python -W error fd_portal_entropy_third_held_view.py "$eos" results \
      "results/fd-portal-entropy-minimum-slew-matrices-$d.json" \
      "results/fd-portal-entropy-held-cap-envelope-$d.json" \
      "results/fd-portal-entropy-minimum-cap-for-margin-$d.json" |
      cmp - "results/fd-portal-entropy-third-held-view-$d.json"
    python -W error fd_portal_entropy_three_view_inverse.py \
      "results/fd-portal-entropy-minimum-slew-matrices-$d.json" \
      "results/fd-portal-entropy-held-cap-envelope-$d.json" \
      "results/fd-portal-entropy-minimum-cap-for-margin-$d.json" \
      "results/fd-portal-entropy-third-held-view-$d.json" |
      cmp - "results/fd-portal-entropy-three-view-inverse-$d.json"
    python -W error -m unittest test_fd_portal_entropy_third_held_view \
      test_fd_portal_entropy_three_view_inverse
