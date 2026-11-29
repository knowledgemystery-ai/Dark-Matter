# Identify where the bare elastic Taylor error comes from

The lane threshold q=32 categorizes each directed event only. It does
not replace the continuously weighted warm observable. Using the
two time grids, decompose exact warm activity and local Taylor
error by charged-lepton flavor and by both ends of the event.

At 32 panels, events with both ends below 32 account for 99.806%
of signed exact warm response and 99.746% of the net missing
second-order warm response. Near-threshold promotions are not the
primary explanation for this diagnostic with logarithmic width
0.18. Electron and muon second-order signed warm errors relative to
their own responses are -74.54% and -69.77%, respectively. Thus
neither of the two main charged-lepton channels on its own is
captured by the bare truncation.

At the two independently archived actual endpoint occupations,
recover the actual visible temperature and H, and check the local
elastic collision moments. At chart 9.8 and 8.5 MeV the live local
Taylor errors are -84.79% and -86.07% of the exact warm response.
They are within 0.005 of their same-time frozen fractional
errors. This compares only two local endpoints; no full live
diffusion solution or universally valid cutoff is inferred.

~~~sh
export PYTHONPATH=kinetics OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python -W error -m unittest -v test_fd_portal_nonthermal_elastic_jump_origin
python -W error kinetics/fd_portal_nonthermal_elastic_jump_partition.py "$EOS_FILE" \
  kinetics/results/fd-portal-post-transition-direct-2026-11-29.json --segments 32
python -W error kinetics/fd_portal_nonthermal_live_jump.py "$EOS_FILE" \
  kinetics/results/fd-portal-post-transition-direct-2026-11-29.json \
  kinetics/results/fd-portal-nonthermal-endpoint-profile-512-32-8p5MeV-2026-11-29.json.gz
~~~
[Exact lane totals and live endpoint anchors](results/fd-portal-nonthermal-elastic-jump-origin-2026-11-29.json).
