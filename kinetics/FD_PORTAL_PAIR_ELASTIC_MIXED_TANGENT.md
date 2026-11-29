# Elastic scattering can dominate the weak feedback on the pair-created tail

This is a second-order fixed-chart test, not a fully evolved or
observational spectrum. Hold the visible distribution, Hubble
rate, EOS and earlier restart fixed on the same 47.67 to 10.70 MeV
chart. Include the vacuum charged-lepton timelike pair and spacelike
elastic kernels, with the original visible and dark Fermi factors.

Split the first-order continuous occupation history into a pair
increment g_P and an elastic increment g_E. Deposit both first-order
particle ledgers with pivots linear in the final kinetic energy.
After reconstructing the two histories, evaluate the tangent at
the original incoming and outgoing momenta without projecting the
second-order output, as in the
[direct pair-tangent control](FD_PORTAL_PAIR_FEEDBACK_DIRECT_TANGENT.md).
There are four terms: the derivatives of each collision operator
applied to each first-order history, in row (operator), column
(history) order. The terms with unequal row and column are the
mixed contributions.

For an elastic directed event from a to b, the derivative of its
dark Fermi weight f_a(1-f_b) is g_a(1-f_b)-f_a*g_b. Both terms
contribute to the energy and shape, but the outgoing-minus-incoming
particle incidence makes the total elastic derivative conserve
particle number. Tests check the exact derivative against a
central difference and compare the energy difference ledger.
The direct first-order moments and elastic activity are also
checked against their previously archived references.

At 512 radial intervals and 32 time panels, the leading correction in
the smooth q>32 endpoint kinetic window is -2.0196e-4 of the
**combined** pair-plus-elastic linear increment. The dominant term
is elastic redistribution responding to the **pair-created** history:
it contributes 78.67% of the total suppression and is 5.20 times the
pair-on-pair correction. The corresponding total endpoint-kinetic
correction is -7.553e-5 of its combined linear increment. Elastic
redistribution contributes exactly zero net number; its history
does affect number indirectly through the pair operator.

In the dominant elastic-on-pair term, the signed contributions for
events that decrease or increase the smooth tail energy weight
are about -4.11e-11 and +2.54e-11 in endpoint energy per original
dark count. These are mainly from the change in **incoming** dark
occupation; the net change from the final-state blocking factor is
much smaller in this restricted test. The first half in log scale
factor contributes 86.13% of that dominant cross term. This audit is
about smooth event weights, not a pair of sharp populations crossing
a fixed threshold.

All five tested configurations keep the sign and ordering. The
full kinetic-tail correction moves less than 0.5% over the refinement
ladder. Direct archived pair number, kinetic and tail moments close
within 6e-7 in the tested cases, and elastic activity closes within
1.4e-6. The audit sums back to the same term to roundoff.

Adding the linear elastic history to the linear pair result is
not the same as taking the pair-only second-order result and then
appending an independent elastic correction. These four leading
terms do not claim a full solution of the collision dynamics, the
plasma bath response, an abundance, or a CLASS input.

Reproduce from the PR checkout with the pinned normalised EOS:
~~~sh
export PYTHONPATH=kinetics OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python -W error -m unittest -v test_fd_portal_pair_elastic_mixed_tangent
python -W error kinetics/fd_portal_pair_elastic_mixed_tangent.py "$EOS_FILE" \
  kinetics/results/fd-portal-post-transition-direct-2026-11-29.json \
  kinetics/results/fd-portal-redshift-first-order-pair-source-2026-11-29.json \
  kinetics/results/fd-portal-redshift-first-order-elastic-source-2026-11-29.json \
  --radial 512 --segments 32 --mesh 28 --cut 42 --audit
~~~

[Signed terms, gross checks, and refinement cases](results/fd-portal-pair-elastic-mixed-tangent-2026-11-29.json).
