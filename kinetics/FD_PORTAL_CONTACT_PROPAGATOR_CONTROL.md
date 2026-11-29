# Test the zero-transfer propagator approximation on the held late chart

Use the exact reference 10 GeV vector portal, initial state,
kinematics, quadratures and evolving occupation/visible bath/H.
Keep each invariant-mass mesh and endpoint at the existing nodes.
For the pair channel replace the timelike propagator by its
zero-s value, including the same reference width normalization.
For elasticity hold the spacelike factor at its t=0 value.
A reciprocal thermal state remains balanced. This is a comparison
of kernel approximations, not a mass change or a physical error bar.

At the original 10.7 MeV checkpoint, pair-only contact changes
the fully evolved signed warm moment by -0.321906% of the exact
live value. Elastic-only contact changes it by +0.015261%.
Using contact in both channels changes it by -0.306645%, which
is -10.43 times the magnitude of the earlier finite-feedback
correction on the n512 exact reference. The n1024 direct check
gives the same relative warm change; its feedback-relative ratio
is -10.44 because the reference feedback is a small difference.

For all modes the frozen first-order changes add linearly within
the saved numerical tolerance. The separately evolved finite
solutions need not satisfy this identity. The archived 9.8 MeV
snapshots and occupation/energy checks are retained. No scalar,
abundance, or transfer-function conclusion follows.

~~~sh
export PYTHONPATH=kinetics OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python -W error -m unittest -v test_fd_portal_contact_reference test_fd_portal_contact_comparison
for mode in pair elastic both; do
  python -W error kinetics/fd_portal_finite_nonthermal_bath.py "$EOS_FILE" \
    kinetics/results/fd-portal-post-transition-direct-2026-11-29.json \
    --n 512 --segments 32 --fine --rate-one --stop-temperature .0098 --extra-panels 12 \
    --export-profile --contact-mode "$mode"
done
~~~
[Native profiles and signed comparisons](results/fd-portal-contact-comparison-2026-11-29.json).
