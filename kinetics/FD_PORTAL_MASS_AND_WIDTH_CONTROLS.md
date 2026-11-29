# Vary finite mediator mass below threshold while holding the contact normalization

Keep the exact retained chart and event nodes. Vary the mediator
from the 10 GeV reference to 9.5 or 10.5 GeV while keeping the
zero-transfer rates and Γ/M fixed. In the retained pair domain
sqrt(s) never exceeds 3.877 GeV, so neither stress moves a pole
through the retained support; the code asserts the kinematic
condition. The reference kinematics, occupations and solver are
unchanged. The chosen mass/width relation is a test scenario,
not a physically measured joint parameter prior.

On both meshes the 9.5 and 10.5 GeV cases move the original evolved
warm signal by about +0.03330% and -0.02863%, respectively. The
odd component is about -1.05 times the magnitude of the original
finite-feedback correction. Both signs pass independent energy
checks and continue to 9.8 MeV. No scalar result is implied.

Separately hold the mass and zero-transfer normalization fixed
and only vary Γ. Let z=(Γ/M)² and A=(1-s/M²)². A width multiplier c
changes the pair rate by
`(c²-1) z (A-1) / [(A+c² z)(1+z)]`
relative to the original rate. On this retained support monotonicity
puts the largest absolute change at the upper s endpoint. Halving
or doubling Γ changes individual rates by at most 8.13e-8 or
3.26e-7. Multiplying by the saved gross-over-net activity ratio
bounds the frozen signed pair warm change under doubling by
3.26e-7 relative. That algebraic result is not a bound on live
nonlinear evolution, and does not apply at a resonant pole.

~~~sh
export PYTHONPATH=kinetics OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python -W error -m unittest -v test_fd_portal_contact_matched_mass test_fd_portal_width_support_bound
for scale in .95 1.05; do
  python -W error kinetics/fd_portal_finite_nonthermal_bath.py "$EOS_FILE" \
    kinetics/results/fd-portal-post-transition-direct-2026-11-29.json \
    --n 512 --segments 32 --fine --rate-one --stop-temperature .0098 --extra-panels 12 \
    --export-profile --mediator-scale "$scale"
done
python -W error kinetics/fd_portal_width_support_bound.py \
  kinetics/results/fd-portal-nonthermal-endpoint-profile-512-32-2026-11-29.json.gz \
  kinetics/results/fd-portal-nonthermal-extra-collision-panels-2026-11-29.json
~~~
[Live mass comparison](results/fd-portal-contact-matched-mass-2026-11-29.json)
and [frozen width bound](results/fd-portal-width-support-bound-2026-11-29.json).
