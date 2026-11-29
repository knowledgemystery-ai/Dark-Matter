# The later cold population is far from the interior fixed-bath Gibbs reference

In the exact q/E receiving operator, the signed event creates or removes one scalar and one daughter fermion. The active difference `D=N_donor−N_scalar` is therefore constant. The fixed thermal parent equilibrates each active interior event when the interpolated daughter and scalar log odds sum to −E. Because the interpolation reproduces mean energy, add each bin's mean q to its log odds. These new offsets sum to zero in every event. At fixed scalar q the exact geometry contains two distinct donor weights in each adjacent active donor interval, forcing neighboring donor offsets to agree. The donor intervals form one chain. Distinct scalar weights in each scalar interval then force the scalar offset to be the opposite constant. The code checks every such condition on the actual events rather than relying on a continuum argument. For a positive stationary state of the uncapped ODE, the earlier [dissipation identity](https://github.com/knowledgemystery-ai/Dark-Matter/commit/1688cedf5ae88a468069fa0bf6ac08fadd070dad) enforces eventwise balance: each positive-weight term is nonnegative and is zero only at balance.

The resulting equilibrium has `f_scalar=1/expm1(q+μ)` and `f_donor=expit(μ−q)` on the active bins; the strictly increasing equation for D determines μ. Inactive bins are unchanged. An independent relative-entropy evaluation reproduces direct free-energy differences to within 1.0e−13 absolute, and all candidate event rates balance within 3.3e−15 of gross.

| Receivers | μ_donor/T | Stationary N/T³ | Archived .02 N/T³ | Archived/stationary N at q < .003 | Initial free-energy gap dissipated |
|---:|---:|---:|---:|---:|---:|
| 150 | .2259202 | .09150595 | .00509843 | 2.74 million | 1.428% |
| 180 | .2248633 | .09175905 | .00659727 | 3.56 million | 1.457% |
| 240 | .2238117 | .09201178 | .00780241 | 4.21 million | 1.484% |

The q=.003 cold values are computed using fractional shell volumes, as in the [original receiving audit](ONE_TO_TWO_Q_FIRST_RECEIVING_FLOW.md). The large discrepancy is not evidence for asymptotic convergence or a physical population. It shows the `.02` cold feature is not the equilibrium of the same fixed-bath positive interior operator. Boundary stationary solutions, long-time accessibility and any local slowing or maximum of the cold component are **not** ruled out or located by this check.

From `kinetics/`:

    export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
    python -W error one_to_two_q_first_gibbs_reference.py results |
      cmp - results/one-to-two-q-first-gibbs-reference-2026-11-29.json
    python -W error -m unittest test_one_to_two_q_first_gibbs_reference
