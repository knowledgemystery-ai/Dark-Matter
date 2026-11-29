# Crossed visible-statistics tests in pair production and elastic scattering

Keep the exact elastic kinematics, transfer propagator and
azimuthal quadrature. Replace only the visible factor
`f_v(E_{v,i})(1-f_v(E_{v,f}))` with `exp(-E_{v,i}/T)`.
The new forward/reverse ratio remains
`exp[(E_{d,i}-E_{d,f})/T]`, so the dark FD factors restore detailed
balance at the common temperature. Elastic scattering remains
number-conserving. At a given event the classical rate is the FD
rate times `(1+exp(-E_{v,i}/T))(1+exp(-E_{v,f}/T))`, the same
positive multiplier for the reversed event. This does not imply
the same sign for every contribution to **net** kinetic energy.

Use the exact, pair-classical, elastic-classical and both-classical
cases at identical radial and temporal meshes. The mixed contrast
is `both - pair - elastic + exact`. For the frozen chart it vanishes
to floating-point precision, because the two collision operators
are additive at fixed state. A nonzero live mixed contrast tests
the state-mediated response, not a new direct interaction.

On both meshes, elastic-only classical statistics move the original
live kinetic and smooth q>32 kinetic increments by **+0.87386%**
and **+0.71880%**. The original *frozen* number is unchanged exactly;
the elastic-only change to the *live* number is −0.447 ppm because
the changed state feeds back into pair production. Making both
visible legs classical moves the original live number, kinetic and
warm increments by **+8.27081%, +5.88231%, and +2.66239%**.

The original mixed live contrasts are approximately −0.0104 ppm,
−0.0410 ppm and +0.0305 ppm of their respective total exact live
increments. The last is −0.0104% of the original signed (negative)
warm feedback, so the two classical-statistics errors are almost
additive here. The frozen mixed residual is below 1.6e−15 of the
largest frozen increment across both endpoints, and the largest
energy-ledger error is 2.128e−5 of exchanged heat. The 9.8 MeV
continuation does not alter these conclusions.

This is a late 20 MeV fermion check with a free scalar spectator.
Only visible collision statistics are changed; dark occupations
remain FD with their evolved momentum perturbation. The result is
neither a relic calculation nor a continuum estimate.

~~~sh
export PYTHONPATH=kinetics OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python -W error -m unittest -v test_fd_portal_elastic_visible_classical test_fd_portal_pair_visible_classical
for n in 512 1024; do
  for mode in elastic both; do
    extra=()
    if [ "$mode" = both ]; then extra+=(--pair-visible-classical); fi
    python -W error kinetics/fd_portal_finite_nonthermal_bath.py "$EOS_FILE" \
      kinetics/results/fd-portal-post-transition-direct-2026-11-29.json \
      --n "$n" --segments 32 --fine --rate-one --stop-temperature .0098 --extra-panels 12 \
      --export-profile --elastic-visible-classical "${extra[@]}"
  done
done
p=kinetics/results
set --
for n in 512 1024; do
  set -- "$@" "$p/fd-portal-nonthermal-endpoint-profile-$n-32-2026-11-29.json.gz" \
    "$p/fd-portal-pair-visible-classical-$n-2026-11-29.json.gz" \
    "$p/fd-portal-visible-statistics-classical-elastic-$n-2026-11-29.json.gz" \
    "$p/fd-portal-visible-statistics-classical-both-$n-2026-11-29.json.gz"
done
python -W error kinetics/fd_portal_visible_statistics_factorial.py "$@"
~~~

[Four-case contrasts](results/fd-portal-visible-statistics-factorial-2026-11-29.json).
