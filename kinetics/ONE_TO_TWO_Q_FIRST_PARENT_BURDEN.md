# Audit the load on the retained fixed parent bath

The parent stays fixed in the [evolving-daughter trajectories](ONE_TO_TWO_TWO_GEOMETRY_LATE.md). Their paired number and energy ledgers therefore give the integrated **net** number and energy supplied by that reservoir. Compare them to the equilibrium parent population at M/T=.1 and p/T≤26 (four internal states), using independent adaptive and fixed-order momentum integrals. The finite parent reservoir is not evolved.

| Clock | Supplied fraction of retained parent number | Supplied fraction of retained parent energy |
|---:|---:|---:|
| .01 | 0.0343% | 0.0272% |
| .02 | 1.809–1.810% | 2.320–2.321% |

The bulk fractions hide where the instantaneous net load falls. At .02, the net number consumption rate in parent p/T from 6 to 9 divided by the equilibrium number in that band is 6.79 and 7.45 per unit `tΓ`, versus about .077 in the band below 1, in the q/E and split-angle event geometries respectively. These endpoint rates are not time-integrated band depletion; comparing them to a refill or transport rate would require a live-parent model. Moderately different band values are expected from different quadrature nodes; neither result is a certified resolved parent spectrum. The integrated parent energy is the previously reclosed scalar and fermion energy increment, not gross turnover.

From `kinetics/`:

    export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
    python -W error one_to_two_q_first_parent_burden.py results |
      cmp - results/one-to-two-q-first-parent-burden-2026-11-29.json
    python -W error -m unittest test_one_to_two_q_first_parent_burden
