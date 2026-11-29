# Split the closed parent feedback into bulk moments and shape

The [parent-only reset](ONE_TO_TWO_Q_FIRST_LIVE_PARENT_RESET.md) restored both the parent moments and its shape to their initial values. At the same exact closed G180/G216 tΓ=.02 scalar and daughter states, fit a parent Fermi–Dirac curve on the 195 active mother cells to **the current parent number and energy**. The parent capacities and the two fitted moments are retained, and inactive cells are unchanged. Three separated start points recover the same strictly concave entropy maximum at positive temperature. The moment equations reclose to 2.3e−16 relative.

| Parent at fixed closed daughters (16,000 steps) | Current evolved | FD fit with current N and E | Original initial FD |
|---|---:|---:|---:|
| Instantaneous total scalar slope | .3249219 | .5584122 | 1.6458103 |
| Instantaneous direct q < .003 slope | .3138083 | .5473269 | 1.6345333 |

Removing only the non-FD shape recovers **17.68%** of the total gap to the original FD rate (17.68% also for direct cold events). The remainder is associated with changing the parent's moments *along this specified reset comparison*. The scale of an instantaneous rate gap is not an estimate of the impact of physical scattering or of how much number a continuously redistributed trajectory would produce. Both finite-step endpoints give the same qualitative split; no cosmic bath or recoil model is estimated here.

From `kinetics/`:

    export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
    python -W error one_to_two_q_first_parent_moment_reset.py results |
      cmp - results/one-to-two-q-first-parent-moment-reset-2026-11-29.json
    python -W error -m unittest test_one_to_two_q_first_parent_moment_reset
