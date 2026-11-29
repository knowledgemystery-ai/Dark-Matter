# Matching number and kinetic energy does not fix the spectral increment

The [first-order pair-plus-elastic comparison](FD_PORTAL_REDSHIFT_FIRST_ORDER_SPECTRUM.md) specifies a small, signed momentum perturbation at the 10.7 MeV visible endpoint. Fit a dark fermion FD distribution to the unchanged collisionless number and kinetic energy, and fit another to those same moments after adding the exact first-order increments. Project the difference of the two fitted distributions into precisely the same smooth momentum windows. This compares two *responses*, not the absolute shapes of the initial distributions.

Both fits close the number and kinetic energy moments. Consequently the difference between the directly projected source and the FD response sums to zero in both moments. The mismatch is redistribution, not a lost-energy or lost-particle artifact.

- Above the smooth q=8 window, the directly projected increase in endpoint kinetic energy is 1.17102e-5 GeV per original dark count. The FD fit gives 5.14646e-6 in the same units, just 43.95% of that increment. This is a difference in a small perturbation, not a 56% change in the total background tail.
- The next-to-lowest window has a small positive number increment +4.20e-6 per original count in the prescribed source, versus −1.97e-4 in the FD response. Matching two integrated moments does not determine even the sign in every momentum window.
- Two independent quadratures agree to 2.43e-15 in the stated moment units. The analytic linearized FD response and the exact nonlinear two-moment fit differ by at most 3.74e-7 in number and 5.80e-9 in kinetic energy over all individual bands. These are much smaller than the measured shape redistribution in the test.

The result tests a closure choice against a prescribed first-order collision experiment. It does not prove that the physical system is nonthermal or establish an observable relic effect.

```sh
cd kinetics
OPENBLAS_NUM_THREADS=1 python -W error fd_portal_redshift_moment_only_spectral_response.py \
  results/fd-portal-redshift-first-order-spectrum-2026-11-29.json \
  results/fd-portal-post-transition-direct-2026-11-29.json
```
