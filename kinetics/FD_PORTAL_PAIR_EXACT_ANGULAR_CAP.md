# Exact angular cutoff for the two retained dark daughters

At fixed pair energy Q, with dark daughter energies
`(Q ± k sqrt(v) z)/2`, retain both daughters below the same chart
energy ceiling by integrating directly over
`0 ≤ z ≤ clip[(2 E_max − Q)/(k sqrt(v)), 0, 1]`.
Only the dark angular quadrature is rescaled; the visible FD
moments still use the full interval. On a partial dark interval
the spin factor is evaluated at the remapped angles. Tests check
both the flat angular length and the exact P₂ primitive in the
unblocked integral, as well as the eventwise balance ratio.

On the retained q≤64 chart, compare this change in *integration*
to node masking at the **same cutoff**, not to varying the support
or estimating discarded exterior events. On both 512 and 1024
meshes, the relative warm live change is below 4.0e−13 at both
endpoints. The measured shift relative to the signed warm
live-minus-frozen correction stays below 6.0e−11. Subtracting
the nearly equal warm increments at this level is susceptible to
roundoff, so the latter number describes the observed contrast,
not a precision-certified bound. This is a scoped check of the
pair angular mask, not of radial, visible-angle or elastic support.

~~~sh
export PYTHONPATH=kinetics OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python -W error -m unittest -v test_fd_portal_pair_angular_support
for n in 512 1024; do
  python -W error kinetics/fd_portal_finite_nonthermal_bath.py "$EOS_FILE" \
    kinetics/results/fd-portal-post-transition-direct-2026-11-29.json \
    --n "$n" --segments 32 --fine --rate-one --stop-temperature .0098 --extra-panels 12 \
    --export-profile --pair-exact-support-angle
done
p=kinetics/results
python -W error kinetics/fd_portal_pair_angular_support_comparison.py \
  "$p/fd-portal-nonthermal-endpoint-profile-512-32-2026-11-29.json.gz" \
  "$p/fd-portal-pair-exact-angle-cap-512-2026-11-29.json.gz" \
  "$p/fd-portal-nonthermal-endpoint-profile-1024-32-2026-11-29.json.gz" \
  "$p/fd-portal-pair-exact-angle-cap-1024-2026-11-29.json.gz"
~~~

[Matched retained contrasts](results/fd-portal-pair-exact-angle-cap-comparison-2026-11-29.json).
