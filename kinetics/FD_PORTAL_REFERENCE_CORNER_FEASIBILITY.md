# Correlate receiving corners without changing either reference pair count

The [odds-coordinate product map](FD_PORTAL_REFERENCE_MATCHED_PAIR_INCIDENCE.md)
is one point in a larger set of positive four-corner weights that
match the forward and inverse reference counts. Independence of the two
daughter weights is not required. Impose total weight one and mean
normalized inverse ratio one. In this simplex slice the lowest and highest
possible values of any linear moment are attained at single vertices or
pairs of corners bracketing the ratio. Enumerate them. Mixing the two
extrema matches an attainable target; clipping to that range minimizes
absolute moment displacement for each unattainable event.

This is an event-level held diagnostic, not a time-dependent remap used
in the nonlinear solver. The target is deliberately only one **forward**
kinetic observable. Tests compare the range to an independent linear
program, and check degenerate equal-ratio corners. The count constraints
imply the same positive balanced remap can be reconstructed as before;
the diagnostic evaluates the projected observables and Jensen entropy
directly from the chosen corner weights.

In the fine 512-interval checks, forward warm targeting is exactly
feasible on 97.56%–97.92% of the original forward warm kinetic weight.
Its integrated forward q>32 kinetic bias falls from 3.39e-4–3.75e-4
for independent product weights to 4.25e-6–4.57e-6. But its inverse
warm moment is biased by roughly -2.14e-4 to -2.37e-4, versus smaller
positive errors with product weights. Targeting **total** forward
kinetic energy instead gives much larger errors in both warm directions.
Use the result to separate what is exactly feasible for each event
from claims about simultaneous precision. All choices preserve the
two count constraints and the expected nonnegative reference entropy
excess. None is validated as a live-spectrum default.

Reproduce with the pinned normalised EOS:
~~~sh
export PYTHONPATH=kinetics OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python -W error -m unittest -v test_fd_portal_reference_corner_feasibility
python -W error kinetics/fd_portal_reference_corner_feasibility.py "$EOS_FILE" \
  kinetics/results/fd-portal-post-transition-direct-2026-11-29.json --n 512 --fine
~~~
[Raw feasibility and signed bias receipt](results/fd-portal-reference-corner-feasibility-2026-11-29.json).
