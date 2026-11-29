# Separate redshift from later collisions in the fermion pressure

Compare the two archived 9.8 and 8.5 MeV chart endpoints. Use the same
initial conditions, exact EOS, retained q mask, microscopic model and
angular quadratures. First redshift the recorded 9.8 MeV comoving
distribution to the later scale holding its occupancies fixed. Then
compare with the actual 8.5 MeV endpoint evolved with collisions.
The two calculations use the same free baseline at the comparison
scale, and the original 10.7 MeV observable checkpoint is exact.

Pure redshift reduces comoving pressure by 18.7324% between the two
scales. Newly included collisions add 3.3235e-6 of the redshift-only
total pressure, or 0.19124% of the earlier retained collision increment
evaluated at that same later scale. Total comoving number changes
by 9.2169e-7 due to later collisions and is unchanged by pure redshift.
The 512 and 1024 interval calculations agree. The fractions use
different denominators by design: none describes relic abundance or
the separately prescribed scalar pressure.

~~~sh
export PYTHONPATH=kinetics OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python -W error -m unittest -v test_fd_portal_nonthermal_redshift_endpoint
python -W error kinetics/fd_portal_nonthermal_redshift_endpoint.py \
  kinetics/results/fd-portal-nonthermal-endpoint-profile-512-32-2026-11-29.json.gz \
  kinetics/results/fd-portal-nonthermal-endpoint-profile-512-32-8p5MeV-2026-11-29.json.gz
~~~
[Matched two-endpoint moments](results/fd-portal-nonthermal-velocity-redshift-2026-11-29.json).
