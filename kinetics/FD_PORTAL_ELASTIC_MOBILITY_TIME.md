# Preserve elastic equilibrium between time anchors without smearing its source

A pair of balanced anchor matrices does not in general remain
balanced if interpolated directly. Its thermal equilibrium changes
with visible temperature and with the physical energies of the
comoving pivots. Instead remove the Boltzmann direction factor
at each anchor, interpolate the positive **symmetric mobility**,
then restore the forward/backward factors using the actual
intermediate energies and visible temperature.

Four mobility interpolants are held against simple directed linear
interpolation. The linear and square-root forms preserve balance
but are not generically more accurate off equilibrium. Entrywise
logarithmic interpolation uses a positive linear fallback when
one anchor lacks an entry; if both entries are zero it keeps zero.
For the **log-amplitude** mode, write each symmetric matrix as
its positive sum times its normalized shape. Interpolate the
scalar amplitude logarithmically and the normalized shape
convexly. This avoids treating sparsely supported individual
matrix entries as smooth exponentials; a wholly empty anchor
uses the positive linear fallback instead.

Measure the deviation on an actual independently computed
midpoint matrix, at five chart locations and four widths in
log scale factor, for both endpoint kinetic energy and the
smooth q>32 endpoint-kinetic source. On the finer 256-radial,
28-event-order test, the worst 64-interval endpoint kinetic
bias from linear mobility is 0.0722%, versus 0.00245% for
log amplitude; the warm-band equivalents are 0.0647% and
0.00196%. The entrywise log method that looked good in one
early pilot reaches 2.86% and 2.76% at that same finer comparison.
The worst biases over the other tested widths also favor
log amplitude in the two tested resolution configurations.
All reconstructed mobility modes keep the equilibrium L1
residual below 5e-16 of gross activity, while fine directed
interpolation leaves as much as 1.01e-4 at 64 intervals.
Having exact thermal equilibrium does not determine off-equilibrium
interpolation accuracy. These comparisons are held chart probes,
not an error bound or evidence for a complete cosmological solution.

Reproduce using the pinned normalised EOS:
~~~sh
export PYTHONPATH=kinetics OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python -W error -m unittest -v test_fd_portal_elastic_mobility_time
python -W error kinetics/fd_portal_elastic_mobility_time.py "$EOS_FILE" \
  kinetics/results/fd-portal-post-transition-direct-2026-11-29.json \
  --n 256 --order 28 --cut 42
~~~
[Midpoint probe data and tabulated maxima](results/fd-portal-elastic-mobility-time-2026-11-29.json).
