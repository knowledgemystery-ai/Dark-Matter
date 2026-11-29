# Check a number-conservative continuous cell reconstruction

Use the exact archived frozen and finite profiles. On each shell cell,
write the occupation increment as a constant plus an affine term
centered on the phase-volume centroid. Set the constant by the cell
number, and choose the slope to reproduce the pivot's actual terminal
kinetic energy. Local mass and energy, respectively, are then the
first two cell constraints. The continuous base occupation is the
original free reference, not an invented thermal fit.

This unconstrained affine reconstruction has a counterexample: on all
three tested meshes it makes the highest-q cell negative. A monotone
fill calculation bounds the kinetic moment of a physical occupation
on the cell; the specified kinetic moment is feasible but only about
3.5e-9 of the allowed full range below the upper extreme. This does not
justify forcing a sharply concentrated distribution into that cell.

Instead, make only the final cell constant, preserving its number and
explicitly relaxing exact local energy there. The resulting
reconstructions satisfy the full interval bounds by combining the
monotone baseline bounds with the affine endpoint perturbations.
Across the runs, the total variation of the kinetic moment defects is
below 4e-15 of the magnitude of cell kinetic moments. The final cell is
less than 1.5e-10 of the signed warm kinetic increment. No cell is clipped
or used to update the previously evolved state.

At 512 intervals, the absolute warm moment error decreases from
5.62e-4 in the unconstrained global linear interpolation to 2.34e-4 in
this finite-volume reconstruction. At 1024 it decreases from 1.41e-4
to 5.85e-5. Evaluating the masses at the pivots alone is more accurate
for this diagnostic (1.57e-4 and 3.91e-5, respectively), but is a
discrete measure, not a continuous shape. This comparison neither
selects a unique continuum profile nor establishes a transfer function.

~~~sh
python -W error kinetics/fd_portal_nonthermal_conservative_profile.py \
  kinetics/results/fd-portal-nonthermal-endpoint-profile-512-32-2026-11-29.json.gz
~~~
[Constraint, counterexample and fallback evidence](results/fd-portal-nonthermal-conservative-profile-2026-11-29.json).
