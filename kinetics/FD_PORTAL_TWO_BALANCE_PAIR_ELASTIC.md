# Check the finite feedback after restoring both thermal and chemical balance

Extend the [finite prescribed-chart solve](FD_PORTAL_TIME_BALANCED_PAIR_ELASTIC.md)
by restoring the pair ratio exp(-(E_i+E_j)/T) at the actual
intermediate pivot energies, as well as preserving the elastic
ratio exp((E_i-E_j)/T). On a held bath at the common temperature,
both channels vanish at the zero-chemical-potential Fermi state.
The elastic and pair entropy ledgers are kept separately.
These are instantaneous collision fixed points, not solutions
for a changing equilibrium occupation without an appropriate drift.

There are two positive choices for evaluating the shared pair
mobility at time anchors. The **original mean** takes the
geometric mean of forward and inverse event weights before
deposition. The **projected mean** deposits the original forward
and inverse weights separately, then takes their geometric mean.
The second can only increase an individual cell-pair mobility
relative to the first for the same event weights, by Cauchy–Schwarz;
that inequality is not a statement about any signed moment.
Interpolate the anchored total mobility amplitude logarithmically,
and its normalized shape convexly, before restoring the physical
directional ratios. Neither variant is the special
[count-fitted alternative](FD_PORTAL_REFERENCE_MATCHED_PAIR_INCIDENCE.md).

With the original mean at 512 radial intervals and 128 time
panels, physical-rate feedback relative to the matched combined
linear increment is -2.83444e-5 in total number, -7.54510e-5
in endpoint kinetic energy and -2.01616e-4 in the smooth q>32
kinetic window. On the matched 512-interval comparison, switching
the order of geometric averaging and deposition changes the
three ratios by less than 3.5e-5 of their sizes. This is not a
noticeable change in the feedback on this chart. The closely
matched held-balance controls are numerically different, so one
is not an algebraic replacement for the other.

The fine intermediate Fermi residual is below 1.8e-16 of gross
pair activity and 5e-16 of elastic activity. The discrete pair
and elastic entropy production is nonnegative on the sampled
midpoint chart operators and the independent channel ledgers
agree to roundoff. SSP and DOP finite differences agree to
1.2e-7 relative to the small correction at the finest resolution.
The leading tangent agrees with the independent original-event
mixed calculation within 0.16% of its size in the same three
moments. These are checks of paired differences and their
local balance, not an absolute nonlinear accuracy guarantee.

The bath and Hubble trajectory remain prescribed. The comparison
measures finite-minus-matched-linear feedback and an independently
computed leading tangent. It is not a transport or abundance
prediction for an evolving bath.

Reproduce with the pinned normalised EOS:
~~~sh
export PYTHONPATH=kinetics OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python -W error -m unittest -v test_fd_portal_two_balance_pair_elastic
python -W error kinetics/fd_portal_two_balance_pair_elastic.py "$EOS_FILE" \
  kinetics/results/fd-portal-post-transition-direct-2026-11-29.json \
  kinetics/results/fd-portal-pair-elastic-mixed-tangent-2026-11-29.json \
  --radial 512 --segments 128 --order 28 --cut 42
~~~
[Two-mobility finite feedback and entropy receipt](results/fd-portal-two-balance-pair-elastic-2026-11-29.json).
