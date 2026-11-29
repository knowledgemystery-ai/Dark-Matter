# Which late epochs supply the warm tail?

This is a time attribution of the already published first-order time-like pair
source on its fixed collisionless dark-fermion chart. It is not a second physical
trajectory. Full FD visible occupations and the dark frozen occupation enter as
before. The restart and endpoint are unchanged; each particle's kinetic energy
is redshifted to the **same final endpoint**, so contributions from different
times can be added. Inverse removal is accumulated as a separate positive
measure, not subtracted before computing cumulative fractions. Smooth (q>8)
and (q>32) refer to the existing partition with
(q=p,exp(x-x_0)/T_{D,0}), not hard splits or observed wavenumbers.

Record the positive production and inverse directions in 32 equal bins in
(x-x_0=log(a/a_0)) with five time quadrature points per bin. Compare the
normalised CDF at 16 shared time boundaries against two other quadrature
configurations, and independently recover the published whole-interval array
with its original rule and segmentation. Quantile intervals are bin brackets
from the fine numerical integration, not interpolated times or confidence
intervals. This metric says where the perturbation originates, not when the
background fermions were produced.

The visible temperature goes from 47.67 to 10.70 MeV. Halfway in log scale
factor (23.08 MeV), the cumulative shares of each window's *own* full-interval
gross endpoint kinetic energy are:

| Smooth window | Production accumulated | Inverse removal accumulated |
| --- | ---: | ---: |
| All momenta | 91.33% | 89.69% |
| q > 8 | 91.06% | 91.97% |
| q > 32 | 88.76% | 92.85% |

The last half supplies 11.24% of gross production in the extreme q > 32
window versus 8.67% across all momenta. Thus a time cut chosen from
the total kinetic signal slightly understates the relative importance
of late production in that tail. The tail's 90% production threshold is
22.03–23.08 MeV; for inverse removal it is 25.30–26.48 MeV. These are
fractions of two distinct gross integrals, not an inverse-to-production
ratio. The smooth q > 32 window is only 0.482% of gross endpoint kinetic
production across all momenta over this interval.

The CDF changes by at most 5.02e-7 at shared boundaries across the tested rules.
The finest integrated band moments differ by at most 4.77e-8 relative from
the archived original-rule values over active bands. The local directed
number and source energy close to 6.41e-14 relative against the inclusive
formula. [Machine-readable receipt](results/fd-portal-pair-source-epoch-ledger-2026-11-29.json).

Reproduction from the PR root, with the existing pinned normalised EOS on disk:

~~~sh
export PYTHONPATH=kinetics OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python -W error -m unittest -v test_fd_portal_pair_source_epoch_ledger
python -W error kinetics/fd_portal_pair_source_epoch_ledger.py "$EOS_FILE" \
  kinetics/results/fd-portal-post-transition-direct-2026-11-29.json \
  kinetics/results/fd-portal-redshift-first-order-pair-source-2026-11-29.json
~~~

The packet omits elastic scattering, nonlinear feedback, and contributions
outside the held temperature window. The bin comparisons test numerical
resolution on this chart only; they neither bound physical source-systematic
errors nor establish an abundance or observable transfer function.
