# Exact retained polar angles in elastic scattering

At fixed invariant mass and total halo-frame energy, both incoming
and outgoing dark energies have the same linear map from their
polar cosines. Restrict both cosine integrations to the same
interval determined by the retained chart energy, rescale their
Gauss weights, and evaluate the exact transfer and visible Fermi
factors at the remapped angles. The azimuthal rule, retained edge,
elastic propagator, and dark occupations do not change. Fully open
angle blocks remain bit-for-bit unchanged. Unit checks verify
angular Lebesgue area and first moment, common-temperature
detailed balance, kinematic retention, and number conservation.

At fixed q≤64, the largest elastic-only warm live change versus
node masking is 3.18e−14 relative across two radial meshes and
both endpoints. Applying the exact dark angular domain to both
pair and elastic channels changes the warm live increment by
less than 4.62e−13 relative. The much smaller live-minus-frozen
warm contrast changes by less than 2.15e−10 relative in these
runs. The smallest differences involve near-roundoff subtraction,
so the numbers characterize a matched numerical contrast, not a
formal error bound. This does not test population outside q≤64,
change the finite chart, or estimate a continuum or relic result.

~~~sh
export PYTHONPATH=kinetics OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python -W error -m unittest -v test_fd_portal_elastic_angular_support test_fd_portal_pair_angular_support
for n in 512 1024; do
  for mode in elastic both; do
    extra=()
    if [ "$mode" = both ]; then extra+=(--pair-exact-support-angle); fi
    python -W error kinetics/fd_portal_finite_nonthermal_bath.py "$EOS_FILE" \
      kinetics/results/fd-portal-post-transition-direct-2026-11-29.json \
      --n "$n" --segments 32 --fine --rate-one --stop-temperature .0098 --extra-panels 12 \
      --export-profile --elastic-exact-support-angle "${extra[@]}"
  done
done
p=kinetics/results
set --
for n in 512 1024; do
  set -- "$@" "$p/fd-portal-nonthermal-endpoint-profile-$n-32-2026-11-29.json.gz" \
    "$p/fd-portal-pair-exact-angle-cap-$n-2026-11-29.json.gz" \
    "$p/fd-portal-exact-angle-cap-elastic-$n-2026-11-29.json.gz" \
    "$p/fd-portal-exact-angle-cap-both-$n-2026-11-29.json.gz"
done
python -W error kinetics/fd_portal_elastic_angular_support_comparison.py "$@"
~~~

[Matched support-angle contrasts](results/fd-portal-elastic-angular-support-comparison-2026-11-29.json).
