# Re-evolve the 257-point continuous reciprocal witness

Use the already archived continuous witness fitted on the union of
the original chart points and their midpoints. Re-run positive and
negative one-percent strengths at 512 and 1024 radial intervals
with identical angular and time quadratures. Snapshot the 9.8 MeV
state and compare at the original 10.7 MeV checkpoint.

The predicted odd frozen warm response is 1.394250e-16;
the native frozen value is 1.394247e-16 on both radial meshes.
The frozen integrated heat shift is within 8.0e-14 relative to its
own baseline. The re-evolved odd warm shifts are 0.569845 and
0.570689 of the original finite warm-feedback magnitude,
respectively, down from about 1.54 in the 129-point scenario.
All four archived snapshots pass their individual energy checks.

The two scenarios hold the sampled **frozen** local heat trace at
different points. Their difference is not an error bar, an exact
continuum heat match, or an evolving scalar calculation.

~~~sh
export PYTHONPATH=kinetics OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python -W error -m unittest -v test_fd_portal_elastic_bilinear_union_live
for strength in -.01 .01; do
  python -W error kinetics/fd_portal_finite_nonthermal_bath.py "$EOS_FILE" \
    kinetics/results/fd-portal-post-transition-direct-2026-11-29.json \
    --n 512 --segments 32 --fine --rate-one --stop-temperature .0098 --extra-panels 12 \
    --export-profile --elastic-witness kinetics/results/fd-portal-elastic-bilinear-union-witness-2026-11-29.json \
    --witness-strength "$strength"
done
~~~
[Native profiles and odd/even response](results/fd-portal-elastic-bilinear-union-live-2026-11-29.json).
