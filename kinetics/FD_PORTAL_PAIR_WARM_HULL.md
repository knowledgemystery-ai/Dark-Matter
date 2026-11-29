# Map what both warm directions can match under exact reference counts

Keep the two exact reference count constraints of the
[positive corner feasibility study](FD_PORTAL_REFERENCE_CORNER_FEASIBILITY.md).
For four daughter-pivot corners, write r for the corner inverse-to-forward
ratio normalized by the original event ratio, and g for the corner warm
kinetic weight normalized by that of the original event. Positive weights
with sum one and average r equal to one preserve both reference counts.
Their attainable warm pairs are convex combinations of (g,r*g).
The goal is (1,1), corresponding to both original directed warm moments.

The vertices of the probability slice are pure corners with r=1 or
two-corner mixtures bracketing one. Enumerate the resulting polygon,
test the target on its edges and filled triangles, and, if it lies
outside, find the nearest attainable point for the stated metric.
The comparison uses relative Euclidean distance, with a separate
inverse-axis scale of 0.25, 1, or 4. It does not tune the scale to
any one of the held temperatures. Independent linear programming and
convex polygon tests check the construction, including collinear cases.

At 512 intervals, fewer than 2.6e-14 of the original forward warm
weight lies on events where both relative errors are below 2e-11.
This is a statement about the tested four-pivot support and numerical
tolerance, not an impossibility theorem for other discretizations.
Even with a 1e-4 relative Euclidean tolerance only 18.4%–22.9% of warm
weight is attainable. Forward-only targeting had much greater exact
feasibility because it did not require the inverse warm target.

With equal metric scales, the integrated signed forward warm bias
is +1.41e-4 to +1.68e-4 and the inverse bias is -1.00e-4 to -1.11e-4.
Setting the inverse axis scale to four reduces the inverse bias to
roughly -1.2e-5 but raises the forward bias above +2.6e-4.
These integrated errors are not the minimum per-event norm and are
not a global optimizer of the evolved spectrum. The positive count
constraints and the nonnegative reference entropy excess are retained.

Reproduce with the pinned EOS:
~~~sh
export PYTHONPATH=kinetics OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python -W error -m unittest -v test_fd_portal_pair_warm_hull
python -W error kinetics/fd_portal_pair_warm_hull_probe.py "$EOS_FILE" \
  kinetics/results/fd-portal-post-transition-direct-2026-11-29.json --n 512 --fine
~~~
[Exact and approximate feasibility, metric comparisons and refinement](results/fd-portal-pair-warm-hull-2026-11-29.json).
