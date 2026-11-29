# Check a massive fermion daughter with independent q/E and angle coordinates

As a separate route to the original [finite daughter geometry](https://github.com/IskanderAbdullin/Dark-Matter/blob/f77e75a43e99f03c5ae4dc1d732731bbb9ba3fca/kinetics/TWO-MASS-AREA-2026-11-25.md), keep a massless scalar and a massive fermion daughter of mass (m<M). Write (K=(M-m)(M+m)/2). The exact scalar momentum is (q=K(E+Pmu)/M^2). In direct coordinates the lower parent energy is ((K^2+M^2q^2)/(2Kq)); the boosted decay and parent phase-space factors give a uniform factor (g M^3/(4pi^2 K)) in ((q,E)) for isotropic decay per prescribed rest width. Independent integration in parent momentum and decay cosine includes the same cut and the exact daughter energy (E-q).

For (M/T=.1), parent (P/Tle26), and the initial FD fermion daughter at ξ=.99, the two independently integrated forward sources below q=.001 agree to 2.3e−13 relative on mass ratios 0, .1, .5, .9 and .99. The massless value .00000038212214 reproduces the [previous independently admitted source](ONE_TO_TWO_Q_FIRST_FROZEN_SEED.md). At (m/M=.99) the corresponding forward source is .00044686086 **per the same prescribed rest width**. The change reflects the newly cold two-body kinematics and the dimensionless normalization. A physical decay width and matrix element may themselves change near threshold; this static geometry says nothing about the absolute physical rate, stimulated nonlinear evolution, or a physical abundance.

From `kinetics/`:

    python -W error one_to_two_massive_donor_q_coordinate.py |
      cmp - results/one-to-two-massive-donor-q-coordinate-2026-11-29.json
    python -W error -m unittest test_one_to_two_massive_donor_q_coordinate
