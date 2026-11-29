# Restrict the warm-shape stress to reciprocal elastic rate changes

A static shell profile can match global moments without being dynamically
reachable. This narrower diagnostic perturbs only exact elastic event
rates on the established frozen chart. Give each charged-lepton flavor
and unordered pair of q bins one factor. Multiplying both directions
by the same positive number keeps the forward/reverse ratio unchanged
and leaves elastic number exactly neutral. The imposed rate box is
±1%, not a measured kernel uncertainty.

The 32-panel reference recovers the independently integrated signed and
absolute warm rates. In this numerical box, the linear warm extremum
relative to the original signed warm signal is 0.9424% if integrated
local heat is held fixed, 0.8741% with endpoint kinetic energy also
held, and 0.8161% with endpoint pressure held as well. The box is
symmetric, so the opposite rate perturbation has the opposite exact
linear effect on the frozen chart. Both time grids agree to about
5.3e-6 in these relative sensitivities.

The witness and scaled numerical dual check are archived. This is a
static restricted sensitivity of the prescribed model, not a probability
interval, a quadrature error, or a prediction for a re-evolved state.

~~~sh
export PYTHONPATH=kinetics OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python -W error -m unittest -v test_fd_portal_nonthermal_elastic_balanced_sensitivity
python -W error kinetics/fd_portal_elastic_balanced_sensitivity.py "$EOS_FILE" \
  kinetics/results/fd-portal-post-transition-direct-2026-11-29.json --segments 32
~~~
[Reciprocal witnesses and moment controls](results/fd-portal-nonthermal-elastic-balanced-sensitivity-2026-11-29.json).
