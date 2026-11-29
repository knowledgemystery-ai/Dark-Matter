# Match both reference pair counts, with an explicit warm-energy trade-off

The [geometric pair remap](FD_PORTAL_BALANCED_PAIR_INCIDENCE.md)
restores zero-chemical-potential Fermi equilibrium, but trades
away some precision in the two off-equilibrium gross rates.
This test asks whether one can enforce both gross count directions
at a single fixed reference without losing the equilibrium.

For a reference occupation f, interpolate each daughter on its
two bracketing pivots in the monotone coordinate r = exp(E/T) f/(1-f),
not in energy. Deposit the exact original gross forward weight
with the product of the two interpolation weights, divide by the
two reference blocking factors on the pivots, and restore the
bare reverse direction with exp((E_i+E_j)/T). The new gross
forward count equals the original because the weights sum to
one. The new inverse count equals the original because the
average of the product of the two independent r values is the
original product. The same restored bare ratio still gives exact
common-temperature, zero-chemical-potential equilibrium.
These statements concern the retained support and the one
reference only. The tested visible temperature exceeds the
reference redshifted dark momentum scale at every held state.

On the physical held event kernels, both reference counts and
the equilibrium close to roundoff across both event rules.
Energy-weighted moments do not share that count guarantee.
At 512 radial intervals in the finer checks, the forward smooth
q>32 endpoint-kinetic bias is 3.39e-4–3.75e-4 after reference
matching, versus 1.04e-5–1.35e-5 for geometric mobility.
Exact reference counts therefore do not imply a more accurate
integrated warm source. The inverse tail and total inverse
kinetic diagnostics behave differently.
Use the count-matched remap as a sensitivity reference, not the
default for the existing warm-energy solve.

For each matched event the entropy comparison is also signed.
Its new reverse-to-forward ratio averages to the old ratio under
the positive product weights, and (r-1) log(r) is strictly convex
for r>0. Jensen's inequality therefore allows a nonnegative
increase in entropy production at the reference, even with both
gross counts fixed. The 512-interval fine entropy excess is
1.60e-5–2.88e-5 relative to the original reference entropy.
No claim is made about finite nonlinear histories or a relic
spectrum.

Reproduce with the pinned normalised EOS:
~~~sh
export PYTHONPATH=kinetics OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python -W error -m unittest -v test_fd_portal_reference_matched_pair_incidence
python -W error kinetics/fd_portal_reference_matched_pair_incidence.py "$EOS_FILE" \
  kinetics/results/fd-portal-post-transition-direct-2026-11-29.json --fine
~~~
[Directional count, energy, and entropy evidence](results/fd-portal-reference-matched-pair-incidence-2026-11-29.json).
