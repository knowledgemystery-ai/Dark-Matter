# Evolve the reciprocal rate-box witnesses rather than just reweighting a frozen state

Construct a symmetric rate witness at the original 32-step checkpoint
with 64-panel composite Simpson weights, equal to the frozen SSPRK
quadrature. Match the three frozen elastic integrals (local heat,
endpoint kinetic energy and pressure) while maximizing signed warm
response. Apply the same positive multiplier to both event directions
in each unordered bin; an exact thermal state remains balanced.

Now evolve the two +/-1% reciprocal box perturbations including both
pair and elastic processes, actual occupations, visible entropy and H.
Use the original checkpoint at chart 10.7 MeV and continue the same
runs to produce the later archives at 9.8 MeV. At the original
checkpoint, the frozen odd warm shift is +6.1721e-16 in the native
normalization, as predicted by the matched frozen witness. Frozen heat
and ordinary endpoint kinetic remain matched within 2e-12 relatively.

The actual evolved odd warm shift is +6.1562e-16, or 2.529 times the
magnitude of the original finite-minus-frozen warm correction.
The even part is only -2.33e-21. The usually frozen constraints are
not assumed exact on the re-evolved states. Terminal retained pressure
at 9.8 MeV changes by +1.713e-6 and -1.716e-6 of the baseline
retained increment for the -/+ signs, respectively. Both true energy
ledgers are still separately checked.

The one-percent box and selected linear witness are deliberately
imposed sensitivity tests, not physical error bars, updated cross
sections, or distributions in the separate scalar model.

~~~sh
export PYTHONPATH=kinetics OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python -W error -m unittest -v test_fd_portal_elastic_reciprocal_box
gzip -dc kinetics/results/fd-portal-nonthermal-elastic-64-panel-tape-2026-11-29.json.gz >/tmp/elastic-tape.json
python -W error kinetics/fd_portal_make_elastic_witness.py /tmp/elastic-tape.json >/tmp/elastic-witness.json
for strength in -.01 .01; do
  python -W error kinetics/fd_portal_finite_nonthermal_bath.py "$EOS_FILE" \
    kinetics/results/fd-portal-post-transition-direct-2026-11-29.json \
    --n 512 --segments 32 --fine --rate-one --stop-temperature .0098 \
    --extra-panels 12 --export-profile --elastic-witness /tmp/elastic-witness.json \
    --witness-strength "$strength"
done
~~~
[Matched live and frozen witness ledger](results/fd-portal-nonthermal-elastic-live-box-2026-11-29.json).
