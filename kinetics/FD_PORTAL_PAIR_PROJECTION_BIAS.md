# Separate two errors in positive receiving-cell pair projection

This is a **held-state** numerical test on the existing late, fixed Hubble
and temperature chart, with the restricted charged-lepton vacuum portal.
The dark occupation remains the actual freely redshifted FD initial shape.
No timed update of the distribution, elastic scattering, bath response,
relic abundance, or CLASS interpretation is attempted.

Each daughter energy $e$ is projected onto its two neighbouring at-time
energy pivots $E_L,E_R$. Both daughters are deposited with joint
nonnegative subevent weights; use the occupations on those exact receiving
cells. This gives zero gain in a full cell and zero removal from an empty
one. It does not in general give the same rates as evaluating the occupation
at the actual outgoing momenta. For each direction, keep three separate
energy ledgers:

1. $Q_{\mathrm{exact}}$: the original event energy and the exact collisionless
   occupation at the original two daughter momenta.
2. $Q_{\mathrm{parent}}$: the original event energy, but the joint cell-averaged
   Pauli factors. $Q_{\mathrm{parent}}-Q_{\mathrm{exact}}$ is the rate reweighting.
3. $Q_{\mathrm{grid}}$: the same subevent weights as in step 2 with the pivot
   energies as deposited. $Q_{\mathrm{grid}}-Q_{\mathrm{parent}}$ is the pure
   projection defect. The deposition energy against these pivot energies
   agrees with the independent pair ledger.

For a two-pivot daughter, the average displacement under a weight $g$ is

$$
   \sum_i w_i g_i(E_i-e)=w_L w_R(E_R-E_L)(g_R-g_L).
$$

The defect of a pair is this expression for either daughter times the
weighted $g$ of its partner, summed over the two choices. A monotone
decreasing occupation makes this positive for production and negative
for inverse removal, so the projection term alone **raises** net dark
energy. The original parent energy can be outside the convex hull of the
allowed subevents, even when the raw geometric projection includes it:
for example, if only the upper of two pivots is empty for both daughters,
only the upper-upper forward subevent is available. Do not require a
nonnegative redistribution that preserves the unprojected energy there.

At 47.67, 23.08 and 10.70 MeV, the projected net total-energy errors are
negative, although the pure projection defect on that net is positive.
The rate-reweighting term dominates with the opposite sign. In particular
the 32-interval grid overestimates gross inverse energy by approximately 5.28% to 7.13%,
while the net energy is underestimated by 0.094% to 0.267%. Refining to 512
intervals cuts the remaining gross inverse error to 0.020% to 0.027%;
the net underestimate is at most 0.00103%. Every halving of grid spacing
reduced the net error by 3.98–4.07 times on these tests. Two event quadratures
agree on the compared relative bias estimates within 0.95% of their sizes.
An apparently accurate net moment is not evidence that both gross directions
are equally accurate.

The quoted local total-energy errors include the rest mass and are not
momentum-band or kinetic-only convergence tests. The exact unprojected
formula is separately checked against the inclusive pair source, while
each projected comparison uses the same retained support. The measured
cutoff leakage is recorded in the [receipt](results/fd-portal-pair-projection-bias-2026-11-29.json).
This tests one fixed collisionless family only; a nonlinear solution can
reorder the relevant slopes and requires fresh convergence studies.

From the PR root with the exact prior checkpoint and normalised EOS:
~~~sh
export PYTHONPATH=kinetics OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python -W error -m unittest -v test_fd_portal_pair_projection_core
python -W error kinetics/fd_portal_pair_projection_probe.py "$EOS_FILE" \
  kinetics/results/fd-portal-post-transition-direct-2026-11-29.json
~~~
