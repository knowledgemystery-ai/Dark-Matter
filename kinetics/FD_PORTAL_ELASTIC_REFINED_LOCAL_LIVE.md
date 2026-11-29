# Evolve the refined reciprocal witness with the sampled frozen heat trace held

Use the 24-bin, 129-sample reciprocal rate witness and opposite one
percent strengths. Evolve both signs on the same reference with the
actual finite occupancies, visible bath and Friedmann update. Test 512
and 1024 radial intervals using the same angular and time quadratures.
The thermal constraint belongs to the frozen test, not to the new
evolved heat trace.

The independent 128-panel tape predicts an odd frozen warm shift of
2.73266e-16. The native frozen result is 2.73391e-16 on both radial
meshes, with a relative integrated frozen heat shift of only about
1.0e-13. The native ordinary kinetic odd changes by about 3.0e-18,
a small quadrature residual rather than an exact equality claimed
for the new grid.

At the original 10.7 MeV checkpoint, the evolved warm odd shift is
1.1185 and 1.1201 times the absolute original nonlinear warm feedback
at 512 and 1024 intervals. The 9.8 MeV snapshots and both energy-ledger
checks are retained. This verifies that the refined admissible rate
variation still matters in the actual solver; it does not establish
a physical uncertainty, a continuously fixed heat history, or an
evolved scalar spectrum.

~~~sh
export PYTHONPATH=kinetics OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python -W error -m unittest -v test_fd_portal_elastic_refined_local_live
for strength in -.01 .01; do
  python -W error kinetics/fd_portal_finite_nonthermal_bath.py "$EOS_FILE" \
    kinetics/results/fd-portal-post-transition-direct-2026-11-29.json \
    --n 512 --segments 32 --fine --rate-one --stop-temperature .0098 --extra-panels 12 \
    --export-profile --elastic-witness kinetics/results/fd-portal-elastic-refined-local-witness-2026-11-29.json \
    --witness-strength "$strength"
done
~~~
[Matched live and frozen refined-basis witness](results/fd-portal-elastic-refined-local-live-2026-11-29.json).
