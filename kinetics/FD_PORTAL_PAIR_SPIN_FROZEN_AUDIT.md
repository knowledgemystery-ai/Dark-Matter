# Frozen pair spin contrast by flavor and direction

An independent contraction separates the retained frozen difference
on removing the P₂ term. For each invariant energy and parent boost,
the spin term is the product of the visible P₂ angular moment and
the dark P₂ angular moment. The latter includes the exact
redshifted dark occupations, retention of **both** daughters in
q≤64, and the two-daughter endpoint observable. This reconstruction
never subtracts two large evolved totals and never evaluates an
elastic event. The visible and dark angular products are evaluated
separately for production and inverse directions; the displayed
inverse contribution includes the net-rate sign.

At the original chart, for the number decrement caused by removing
P₂, the production contribution is 101.504% of the net shift and the
inverse contribution opposes it by 1.504%. For the **positive** smooth
q>32 kinetic shift the production contribution is 100.140% and the
inverse contribution opposes it by 0.140%. Electron production alone
is 89.675% of the warm shift and muon production is 10.465%; the tau
contribution is negligible on this retained chart. In particular,
the frozen warm shift is not dominated by cancellation between
forward and inverse terms. That statement is different from the
cancellation **between live and frozen shifts** in the nonlinear
feedback comparison.

Using the same time abscissae as the frozen reference, independent
composite Simpson integration reproduces all three observed
frozen differences at both endpoints within 9.7e−11 relative.
Refining the time quadrature by four changes the three original
differences by less than 4.0e−7 relative at fixed momentum quadrature.
This is a time-refinement diagnostic, not a continuum claim. It
uses only the retained 20 MeV vacuum charged-lepton model and the
held scalar spectator.

~~~sh
export PYTHONPATH=kinetics OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python -W error -m unittest -v test_fd_portal_pair_spin_frozen_audit
python -W error kinetics/fd_portal_pair_spin_frozen_audit.py "$EOS_FILE" \
  kinetics/results/fd-portal-post-transition-direct-2026-11-29.json \
  kinetics/results/fd-portal-pair-spin-comparison-2026-11-29.json
~~~

[Direction and flavor data](results/fd-portal-pair-spin-frozen-audit-2026-11-29.json).
