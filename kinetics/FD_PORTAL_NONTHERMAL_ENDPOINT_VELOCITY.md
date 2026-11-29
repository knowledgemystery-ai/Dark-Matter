# Separate the retained fermion velocity and pressure increment from its baseline

Use the exact archived late frozen and finite shell captures. Independently
integrate the known analytic free distribution and then add only the
measured retained increments. Use exact `p/E` powers and pressure
`p²/(3E)`, with the actual terminal scale factor. The frozen/finite
comparison keeps the same number measure. Under pure redshift of a fixed
comoving distribution, the test recovers d(comoving energy)/d ln(a) =
-3 times comoving pressure. No nonrelativistic approximation is used.

At the 9.8 MeV chart endpoint, the representative fermion rms speed is
0.64109 in c units and P/rho is 0.15391. The retained induced pressure
increment is +0.16760% of the free pressure. Finite feedback beyond the
frozen increment changes the **total** pressure by -2.115e-7 relative,
not by 0.16760%. The independent free quadratures agree at the stated
numerical precision. The analytic free q>64 tail bound is below 1.2e-23
relative to each named free moment; that is not a bound on the
uncomputed collision increment.

A constant-per-cell measure and a pivot measure differ in retained
pressure by 2.80e-5 at 512 intervals and 7.01e-6 at 1024, at identical
collision and time quadratures. The difference is reported separately
from the physical finite response. These are diagnostics of the
restricted 20 MeV fermion, not the free spectator scalar, the proposed
86 eV candidate, or a CLASS or transfer-function result.

~~~sh
export PYTHONPATH=kinetics OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python -W error -m unittest -v test_fd_portal_nonthermal_endpoint_velocity
python -W error kinetics/fd_portal_nonthermal_endpoint_velocity.py \
  kinetics/results/fd-portal-nonthermal-endpoint-profile-512-32-2026-11-29.json.gz
~~~
[Independent free and retained moments](results/fd-portal-terminal-velocity-2026-11-29.json).
