# Which occupations drive the weak fixed-chart pair correction?

Start with the exactly matched projected pair model and fixed late
background of the [occupation feedback test](FD_PORTAL_FIXED_CHART_PAIR_FEEDBACK.md).
At order lambda squared, accumulate the Jacobian of the frozen collision
operator applied to the already accumulated linear perturbation. Tag it
by channel (production or minus inverse removal) and by whether the
Jacobian differentiates a target occupation or its collision partner.

For u = 1-f and linear occupation perturbation g, the production tags
before dividing by each phase volume are -g*(F@u) and -u*(F@g).
The inverse-removal tags for the **signed net** source are -g*(R@f)
and -f*(R@g). These are tangent terms, not probabilities or the two
gross event rates. A negative inverse tag means that growing occupation
adds removal and thus lowers the signed net gain. The symmetric matrices
make the two tags equal for total number within each direction, but not
necessarily for kinetic energy after momentum weighting.

Use two exact Gauss nodes on each convex time interpolation panel as in
the previous test. Independently reconstruct both the full linear
moment and summed leading tangent from the archived comparison, then
split in time. Endpoint kinetic energy always uses the 10.7 MeV
endpoint, even for contributions created earlier.

At 512 radial intervals and 128 time panels, enhanced inverse removal
accounts for 87.05% of the signed leading number suppression, 88.85%
of the endpoint-kinetic suppression, and 94.06% in the smooth q>32
endpoint kinetic window. Of the inverse contribution in that last
window, 98.48% arises from the target-occupation tag. Conversely,
96.88% of the much smaller production contribution there is from the
partner-occupation tag. These are shares of a small correction, not
shares of dark matter, nor ratios of gross forward and inverse rates.

For q>32, the first half in log scale factor contributes 85.14% of
this leading suppression, compared with 88.76% of the matched linear
perturbation. The leading feedback therefore has slightly more relative
weight at later times, rather than simply tracking the cumulative
linear increment. Across the five tested grids or event rules the
listed fractions change by less than 0.014 percentage points.
The split reproduces the earlier total and the independent number
tag symmetry to roundoff.

This is a diagnosis of the leading same-grid pair correction only. It
does not establish the partition of a nonlinear collision operator
including elastic processes, feedback on the bath, or later cosmology.

Reproduce from the PR with the exact archived inputs and normalised EOS:
~~~sh
export PYTHONPATH=kinetics OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python -W error -m unittest -v test_fd_portal_pair_feedback_attribution
python -W error kinetics/fd_portal_pair_feedback_attribution.py "$EOS_FILE" \
  kinetics/results/fd-portal-post-transition-direct-2026-11-29.json \
  kinetics/results/fd-portal-fixed-chart-pair-feedback-2026-11-29.json
~~~

[Time panels, term signs, and refinement cases](results/fd-portal-pair-feedback-attribution-2026-11-29.json).
