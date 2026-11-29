# Explicit warm ambiguity at fixed number, energy, pressure and speed

The previous maximum-entropy fit failed on the held-out warm
observable. That could be a weakness of the chosen estimator.
Here construct two positive, monotone nodal occupations with
the **same four moments**, but distinct warm increments. This
tests identifiability rather than a particular fit algorithm.

Multiply the actual live occupation by a smooth compact bump
on 16<q<38 and balance the moment shifts with four disjoint
compact windows below q=8.5. At the declared mesh, solve the four
linear moment equations for the four compensation coefficients.
Apply the resulting increment with either sign. Every occupied
node changes by at most 5% relatively; coefficients in the four
inner bands are individually below 0.0065%. Both states remain
monotone on the grid and within (0,1). The four total moments
agree with the original within 7.1e−16 relative on both meshes.
The perturbation itself closes to within 1.7e−16 of its absolute
sampled moment activity, checked separately from the full totals.

The smooth warm kinetic half-spread is about 1.22e−14 in the
retained units: **1.47%** of the original live increment relative
to the free reference, and **about 50 times** the magnitude of
the nominal live-minus-frozen warm correction. This compares
to only 0.0804% of the full warm moment; these denominators must
not be confused. The two witness spectra are admissible nodal
shapes, not alternative dynamical solutions of the collision
equation. Neither global maxima nor any continuum, production
or cosmological claim is made.

~~~sh
export PYTHONPATH=kinetics OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python -W error -m unittest -v test_fd_portal_endpoint_moment_null_witness
p=kinetics/results
python -W error kinetics/fd_portal_endpoint_moment_null_witness.py \
  "$p/fd-portal-nonthermal-endpoint-profile-512-32-2026-11-29.json.gz" \
  "$p/fd-portal-nonthermal-endpoint-profile-1024-32-2026-11-29.json.gz"
~~~

[Witness coefficients and residuals](results/fd-portal-endpoint-moment-null-witness-2026-11-29.json).
