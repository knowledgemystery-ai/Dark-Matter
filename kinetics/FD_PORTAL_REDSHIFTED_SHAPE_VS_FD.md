# Separate redshifted fermion shape from common-bath energy sharing

Take the dark **fermion** occupation at the exact 47.67 MeV restart and redshift it collisionlessly: f_x(p)=f_start(exp(x−x_start)p). Use the same visible-temperature chart in all comparisons. This is not an evolved nonthermal solution of the coupled system, and it does not reassign the massless scalar's energy to the fermion.

At each saved clock, build three controls:

1. The exact redshifted fermion distribution, with its comoving number and entropy unchanged.
2. An FD distribution fitted to that fermion's number and kinetic energy, without adding scalar energy to the fit.
3. The earlier collision-off **common-temperature** FD bath chart, which preserves dark fermion number and total dark entropy while keeping the scalar and fermion at one temperature.

The independent event integral puts the actual fermion distribution into the spin-correlated angular weights, with separate positive products for the visible-initiated and inverse reactions. No Boltzmann fugacity factorization is used for the redshifted shape. When given the fitted FD occupation, its number and energy moments reproduce the project's direct FD routine. Independent phase and bath resolutions agree on the rate ratios to 3.37e-9.

## What changes in this finite comparison

Relative to the moment-matched FD fit, the exact redshifted occupation changes the visible-initiated number rate by at most 0.076% over the selected states. The largest inverse number and inverse energy differences are 0.391% and 1.469%. At the 10.7 MeV visible endpoint, the fitted FD entropy is 0.406% higher than the redshifted fermion entropy at the same number and kinetic energy, as expected for the maximum-entropy fit.

The common-temperature chart gives a different kinetic-energy budget. At the last state its dark fermion kinetic energy is 18.78% higher than the redshifted fermion value at the same number. The redshifted inverse number and energy rates are respectively 4.92% and 10.41% lower than that chart. The comparison shows why matching the fermion energy must be distinguished from choosing a thermal shape, and why neither counterfactual establishes the actual dark thermalization rate.

```sh
cd kinetics
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python -W error fd_portal_redshifted_shape_vs_fd.py \
 eos-range.dat results/fd-portal-post-transition-direct-2026-11-29.json
```

Use the exact EOS normalization and restart from the [accepted post-transition calculation](FD_PORTAL_POST_TRANSITION_DIRECT.md). This is a finite vacuum portal control, not a physical relic or a new cosmological trajectory.
