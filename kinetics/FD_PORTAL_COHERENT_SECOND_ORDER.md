# Put the three late leading feedback terms on one collisionless history

Use the [collisionless dark Hubble background](FD_PORTAL_COLLISIONLESS_HUBBLE_WEIGHT.md)
and the same prescribed zero-order visible temperature, exact Fermi
occupation and vacuum charged-lepton interactions. Generate a single
first-order fermion occupation increment by depositing the original
pair and elastic transfers in local energy. The resulting comoving
heat feeds the visible entropy with exactly the opposite sign at the
same quadrature points. Scalar reheating is not included.

At the same time nodes differentiate the collision numerator with
respect to dark occupation and visible temperature, and the inverse
Hubble time conversion with respect to total density. Reconstruct the
accumulated first-order occupation at the original event momenta
for the Pauli term. Differentiate the visible Fermi weights at fixed
physical event kinematics for the temperature term. Neither derivative
is a fitted thermal redistribution of the final fermion spectrum.

For the fine 512-by-32 free-background check, the terms in the smooth
q>32 endpoint-kinetic increment, normalized to the **same** combined
linear result, are -2.01971e-4 (Pauli), -9.26255e-5 (visible temperature)
and +2.43580e-7 (Hubble time conversion). The sum is -2.94353e-4.
For total number and endpoint kinetic energy, the corresponding sums
are -7.92397e-5 and -1.33147e-4. Comparison to the coarser 256-by-16
check changes the combined warm ratio by less than 0.5% of its value.
At matched coarser resolution switching the zero-order Hubble density
back to the common-bath reference changes the normalized warm sum by
less than 1e-5 of its size, while still changing the linear baseline.

The identical first-order heat history closes the separate dark and
visible pressure-work ledgers within 1.8e-6 of cumulative transfer
in the fine check. Elastic response conserves fermion number. This
is a leading weak-rate decomposition at fixed reference geometry and
specified spectator scalar, not a finite, fully coupled cosmological
evolution or a prediction for CLASS.

Reproduce with pinned normalised EOS:
~~~sh
export PYTHONPATH=kinetics OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python -W error -m unittest -v test_fd_portal_coherent_second_order
python -W error kinetics/fd_portal_coherent_second_order.py "$EOS_FILE" \
  kinetics/results/fd-portal-post-transition-direct-2026-11-29.json \
  --radial 512 --segments 32 --fine --background free
~~~
[Response decomposition, channel ledgers and controls](results/fd-portal-coherent-second-order-2026-11-29.json).
