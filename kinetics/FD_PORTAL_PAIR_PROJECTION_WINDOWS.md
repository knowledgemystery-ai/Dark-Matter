# Do accurate pair-source totals imply an accurate warm band?

Use the same three held, freely redshifted fermion states and positive
receiving-cell event projection as the
[total-energy bias test](FD_PORTAL_PAIR_PROJECTION_BIAS.md). Evaluate both
gross directions separately in the existing smooth comoving windows.
At each state measure kinetic energy redshifted to the **same** 10.7 MeV
endpoint, without evolving its distribution. This is not the local total
energy from the preceding test.

For each direction and band, compare the deposition to direct original
momenta and exact collisionless occupations with the same pair mask.
Events with either daughter outside the outermost momentum pivot are
separately bounded by direct integration in each band. This avoids
mistaking a domain truncation for an interpolation error. The exact
unrestricted ledger agrees with the independent published directional
kernel. To avoid magnifying subtraction noise, the signed difference
between the deposited and exact **net** bands is normalised by the sum of
the two exact positive directions, not their difference.

Across all three states, the 64-interval mesh with upper q=64 misses
the total gross forward endpoint kinetic rate by no more than 0.00811%,
but overstates that rate in the smooth q>32 window by 0.953–1.021%.
Its inverse kinetic error in q>32 is +1.22% to +1.52%. At 1024 intervals
the corresponding tail errors are below 0.00401% (forward) and 0.0060%
(inverse). Each grid doubling reduces those tail errors by 3.95–4.06
times in the three event quadratures.

At 512 intervals, expanding the outer pivot from 64 to 96 increases the
tail error by about 21–24%, not because q>64 contributes appreciably
(the directly integrated q>32 forward kinetic leakage is below 2.5e-9
of that band), but because spacing increases throughout the mapped grid.
At q=96, increasing to 567 intervals approximately matches the original
mapped spacing and restores the previous error. Over all meshes, adjacent
event rules differ in q>32 kinetic error estimates by at most 4.0e-5
absolute (0.004 percentage points); for all bands at 512 intervals or
finer their bias estimates differ by no more than 1.12e-5 absolute.
Accurate aggregate moments are insufficient even in this held test.

Use the pinned prior and EOS in the PR tree:
~~~sh
export PYTHONPATH=kinetics OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python -W error -m unittest -v test_fd_portal_pair_projection_windows
python -W error kinetics/fd_portal_pair_projection_windows.py "$EOS_FILE" \
  kinetics/results/fd-portal-post-transition-direct-2026-11-29.json
~~~

See the [numerical packet](results/fd-portal-pair-projection-windows-2026-11-29.json).
These grid errors refer to the held vacuum pair operator only. They set
a numerical comparison scale for a subsequent fixed-bath nonlinear
solver; they do not constrain elastic feedback or predict a relic spectrum.
