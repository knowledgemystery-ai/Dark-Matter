# Change the zeroth-order Hubble background without changing the collision rates

The existing late nonthermal tests hold the *same* prescribed visible
temperature and freely redshifted fermion occupation at each log scale
factor. Their Hubble time conversion came from a common-dark-bath
adiabatic chart. Here replace that dark density by the exact freely
redshifted fermion density and the free radiation scalar. The visible
density, the collision phase-space kernels, and their occupations are
unchanged. This is a background comparison, not the heat-driven
[perturbation of H](FD_PORTAL_LATE_BATH_TANGENT.md).

Evaluate the absolute density and pressure directly from the redshifted
massive distribution and independently redshifting scalar. Test conservation
of fermion comoving count and the energy continuity identity with pressure
work. To distinguish two cancellations, also test changing just the fermion
or just the scalar contribution to H. Those one-at-a-time substitutions
are attribution controls, not self-consistent alternative dark baths.

At the 10.7 MeV endpoint the Hubble shift is -0.1452% with the free
fermion alone, +0.1746% with the free scalar alone, and +0.02966% with
both free. The time-integrated shifts in the smooth q>32 endpoint kinetic
source have the opposite signs: +2.1948e-4 for the fermion substitution,
-2.3185e-4 for the scalar substitution, and -1.2718e-5 for both, relative
to the same combined linear increment. The difference from simply adding
the two individual shifts is -3.49e-7 in that normalization. The
cancellation is why the endpoint Hubble change alone does not describe
the integrated rate change.

Two momentum integrations and two event rules check the result. The
dark continuity identity is independently tested with a centered energy
difference. No scalar reheating, feedback to the visible chart, or
prediction of an evolving cosmological spectrum is claimed.

Reproduce with pinned EOS:
~~~sh
export PYTHONPATH=kinetics OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python -W error -m unittest -v test_fd_portal_collisionless_hubble_weight
python -W error kinetics/fd_portal_collisionless_hubble_weight.py "$EOS_FILE" \
  kinetics/results/fd-portal-post-transition-direct-2026-11-29.json --segments 32 --fine
~~~
[Density, closure, and rate reweighting receipt](results/fd-portal-collisionless-hubble-weight-2026-11-29.json).
