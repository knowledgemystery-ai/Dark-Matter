# Stress the warm interpretation at fixed integrated number, energy and pressure

The archived live shape is one endpoint of the restricted kinetic model.
Here perturb its **discrete retained cells** without re-evolving them.
The constraints preserve total number and energy, with an optional
third pressure constraint, and retain the Pauli occupancy boxes. The
positive and negative cell changes are bounded by a prescribed absolute
number-variation budget. Optimize the signed warm kinetic change at
the original diagnostic scale. Unit tests independently re-evaluate the
archived sparse witnesses and the solver checks the primal–dual gap.

A budget equal to 0.1% of the measured retained collision variation is
only 5.55e-7 of the total retained number. Even with pressure held, it
permits signed changes from -5.20% to +18.71% of the **event warm
increment** at 1024 intervals. Without the pressure constraint the
range is -6.83% to +33.86%. The 512-interval contrast is similar.
Both shape variations can be much larger than the isolated finite
feedback correction; the exact numerical denominators are in the receipt.

These are adversarial static examples within the imposed numerical
budget, not reachable solutions of the collision equation, a statistical
uncertainty estimate, or the proposed scalar distribution. The result
explains why accurate number, energy and pressure alone cannot certify
the warm-spectrum shape.

~~~sh
export PYTHONPATH=kinetics OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python -W error -m unittest -v test_fd_portal_nonthermal_moment_nullspace
python -W error kinetics/fd_portal_nonthermal_moment_nullspace.py \
  kinetics/results/fd-portal-nonthermal-endpoint-profile-1024-32-2026-11-29.json.gz
~~~
[Numeric bounds and witness archive](results/fd-portal-nonthermal-moment-null-2026-11-29.json).
