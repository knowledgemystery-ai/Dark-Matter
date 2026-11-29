# Test the weak feedback tangent at the original collision momenta

The matched-grid calculation in
[fixed-chart pair feedback](FD_PORTAL_FIXED_CHART_PAIR_FEEDBACK.md)
isolates a small effect by comparing evolutions on the same incidence
matrices. This alternative does not evaluate the second-order Pauli
factors on receiving cells and does not project the second-order output.

At each time anchor evaluate production and inverse removal with their
actual freely redshifted occupations. Deposit their first-order number
increments onto either q-linear or endpoint-kinetic-linear pivots to
reconstruct the accumulated one-body perturbation. Both depositions close
the separate positive particle ledgers. Deposition linear in endpoint
kinetic energy additionally closes that moment before interpolation.
Keep the two reconstructed linear histories separate.

At each Gauss time point, interpolate the accumulated first-order
occupation to the original two daughter momenta. Differentiate the
exact original-event Fermi products. Evaluate the two kinetic energies
and the smooth warm window directly at the original momenta, using the
10.7 MeV endpoint for both. Track exterior events separately and also
integrate the direct first-order result on these Gauss points; this gives
an independent normalization and a comparison to the archived direct
pair spectrum.

The 512-radial, 64-time endpoint-kinetic interpolation gives relative
leading feedback of -2.7035e-5 in number, -2.4331e-5 in endpoint
kinetic energy and -3.3578e-5 in the smooth q>32 kinetic window. The
direct first-order measurements agree with the published direct archive
to 4.02e-8 relative across these three summaries. The finite radial
cutoff omits about 5.1e-10 of the forward q>32 baseline kinetic weight.
In common absolute units the largest difference from the matched-grid
tangent is 2.95e-4 relative to the small tangent; using each local
first-order normalization the largest difference is 5.05e-4. Doubling
radial intervals changes the reported ratio by at most 0.19%, and
doubling time anchors changes it by at most 0.11%; those are
effects on the correction, not on the total accumulated distribution.
Changing interpolation coordinates or the event rule has a smaller
effect than either of these tested refinements.

This is a second estimate of the **leading** tangent using a reconstructed
linear history, not a direct evolution of a full unprojected nonlinear
spectrum. The visible EOS and expansion remain fixed; elastic reactions
and thermodynamic backreaction are absent. In the matched feedback note
lambda multiplies collision rates, not the microscopic coupling amplitude.

Reproduce the finest case from the PR checkout using the exact normalised EOS:
~~~sh
export PYTHONPATH=kinetics OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python -W error -m unittest -v test_fd_portal_pair_feedback_direct_tangent
python -W error kinetics/fd_portal_pair_feedback_direct_tangent.py "$EOS_FILE" \
  kinetics/results/fd-portal-post-transition-direct-2026-11-29.json \
  kinetics/results/fd-portal-redshift-first-order-pair-source-2026-11-29.json \
  --n 512 --nt 64 --mapped-energy
~~~
[Refinement cases, support, and absolute comparison](results/fd-portal-pair-feedback-direct-tangent-2026-11-29.json).
