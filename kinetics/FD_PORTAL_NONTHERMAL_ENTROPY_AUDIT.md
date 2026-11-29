# Compare original-event, projected and integrated entropy ledgers

Follow the same finite visible-plus-fermion evolution, with the free
scalar as spectator. At each sampled original collision event define
the Fermi affinity as physical dark energy divided by actual visible
temperature plus the log odds of the interpolated dark occupation.
The pair direction uses the sum of both affinities. Elastic scattering
uses their incoming-minus-outgoing difference with the antisymmetric
directed flux. These are nonnegative entropy production formulas for
positive detailed-balanced original event weights, not interpolated
thermal entropies assigned to the entire dark bath.

Independently evaluate the projected total entropy source by applying
pivot affinities to the deposited number changes. The visible source
is already included with opposite heat sign. Finally compare the time
integral of the projected entropy source with the difference of the
actual visible comoving entropy and the full Fermi grid entropy. Their
agreement checks the integration and is distinct from the physical-event
versus projected entropy difference. In the elastic audit, normalize the
largest microblock roundoff by absolute directed affinity activity
as well as by the often much smaller signed entropy produced there.

The physical-rate 512-by-32 calculation gives positive integrated
comoving entropy, about 1.518106e-8 in the chart's number-density
units. No retained original pair or elastic event term was observed
negative. The projected entropy differs from the integrated original
event sum by +6.10e-7 **of the entropy produced**. The full evolving
state entropy difference differs from the time-integrated projected
source by -3.99e-7 in the same relative sense. Both errors decrease
from the 128-by-8 and 256-by-16 checks. The largest elastic microblock
ledger discrepancy is 3.67e-11 of its generated entropy but only
1.09e-16 when scaled by the absolute directed affinity activity.

This is a sampled audit at the physical rate on the retained support,
not a proof of unconditional entropy stability for a general mesh
projection or a continuum solution. The free scalar remains an
exactly redshifting spectator.

Reproduce with pinned normalised EOS:
~~~sh
export PYTHONPATH=kinetics OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python -W error -m unittest -v test_fd_portal_nonthermal_entropy_audit
python -W error kinetics/fd_portal_nonthermal_entropy_audit.py "$EOS_FILE" \
  kinetics/results/fd-portal-post-transition-direct-2026-11-29.json --n 512 --segments 32 --fine
~~~
[Entropy rates, endpoint ledgers and refinement](results/fd-portal-nonthermal-entropy-audit-2026-11-29.json).
