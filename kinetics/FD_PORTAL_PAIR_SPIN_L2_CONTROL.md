# Isolating the pair spin quadrupole on the retained late FD chart

Remove only the spin-linked Legendre P₂ term in the bath-side
charged-lepton pair kernel, at fixed daughter energies, visible
Fermi–Dirac weights, exact propagators, dark blocking, and elastic
events. This is a diagnostic, not a different spin-averaged model
for dark fermions. It does not change angle-integrated **unblocked**
weights at a fixed parent invariant mass and energy: the mapped
Gaussian rule sums P₂ to zero. Dark blocking depends on daughter
angle, so the physical weighted integral need not agree. A local
test independently checks unchanged event energies, unblocked
angle sums, positivity, and equal-temperature detailed balance in
both directions.

At the original 10.7 MeV observable, removing P₂ changes the live
number, kinetic energy and smooth q>32 kinetic energy by
−84.73 ppm, −20.62 ppm and +1202.94 ppm of their respective
reference increments on both radial meshes. The last absolute
shift is about four times the magnitude of the original
live-minus-frozen warm correction. However, nearly the same
absolute shift occurs in the frozen calculation. Its effect on
the **signed live-minus-frozen warm correction** itself is only
+0.253% of that correction (which is negative): a more negative
correction, not a fourfold increase. The same distinction holds
after continuation to a 9.8 MeV chart temperature. The maximum
absolute energy ledger relative to transferred heat is 2.102e−5
or less, and the maximum number ledger is below 8.0e−14.

These are endpoint *increments* on a pinned 20 MeV fermion chart
with a free scalar spectator, not an abundance or cosmological
bound. Agreement of these two fixed meshes is not by itself a
continuum error bound. The exact inputs are pinned by the solver.

~~~sh
export PYTHONPATH=kinetics OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python -W error -m unittest -v test_fd_portal_pair_spin_l2
for n in 512 1024; do
  python -W error kinetics/fd_portal_finite_nonthermal_bath.py "$EOS_FILE" \
    kinetics/results/fd-portal-post-transition-direct-2026-11-29.json \
    --n "$n" --segments 32 --fine --rate-one --stop-temperature .0098 --extra-panels 12 \
    --export-profile --pair-no-spin-l2
done
p=kinetics/results
python -W error kinetics/fd_portal_pair_spin_comparison.py \
  "$p/fd-portal-nonthermal-endpoint-profile-512-32-2026-11-29.json.gz" \
  "$p/fd-portal-pair-spin-l2-removed-512-2026-11-29.json.gz" \
  "$p/fd-portal-nonthermal-endpoint-profile-1024-32-2026-11-29.json.gz" \
  "$p/fd-portal-pair-spin-l2-removed-1024-2026-11-29.json.gz"
~~~

[Reproducible comparison](results/fd-portal-pair-spin-comparison-2026-11-29.json).
