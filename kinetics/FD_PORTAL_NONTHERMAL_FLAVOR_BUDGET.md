# Attribute the same late nonthermal history across charged-lepton flavors

Track the original-event number, endpoint kinetic, and smooth warm kinetic
increments separately in six channels: pair and elastic, each for electron,
muon and tau. For each comparison evolve one shared state; only the audit
accumulators are extra. The paired runs compare frozen and actual feedback,
not a species-deletion experiment. Direct measured totals are unchanged
exactly at both tested resolutions, and the flavor sum recloses them to
within 1e-12 in each signed observable. Each elastic block conserves number.

At 512 radial intervals and 32 panels, electron/muon elastic scattering
accounts for 9.1355% of the frozen smooth warm increment but 59.3071% of
the finite suppression: 46.2118% through electron elastic and 13.0953%
through muon elastic. The coarse result for all elastic channels is
59.3848%, with the same approximate frozen share. The remaining warm
suppression is predominantly electron pair (24.4255%) and muon pair
(16.2674%). Normalize each finite-minus-frozen channel to the magnitude
of the total difference rather than dividing by its own possibly tiny
net. These are shared-state contributions, not the result of turning
channels off. Vacuum charged leptons, finite late window and the freely
redshifting scalar remain the physical scope.

~~~sh
export PYTHONPATH=kinetics OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python -W error -m unittest -v test_fd_portal_nonthermal_flavors
python -W error kinetics/fd_portal_finite_nonthermal_bath.py "$EOS_FILE" \
  kinetics/results/fd-portal-post-transition-direct-2026-11-29.json \
  --n 512 --segments 32 --fine --rate-one --flavor-audit
~~~
Use `--n 256 --segments 16` without `--fine` for the second archived run.
[Exact shared-history flavor ledgers](results/fd-portal-nonthermal-flavor-budget-2026-11-29.json).
