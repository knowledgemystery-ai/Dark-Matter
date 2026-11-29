# The completed G360 cold state is still growing at the archived clock

Replay the original [interior Gibbs formula](ONE_TO_TWO_Q_FIRST_GIBBS_REFERENCE.md) and [local cold derivative](ONE_TO_TWO_Q_FIRST_LOCAL_COLD_CLOCK.md) on the exact [G360 later endpoint](ONE_TO_TWO_Q_FIRST_RECEIVING360.md). Use its finer 16,000-step trace, not an extrapolated receiving grid.

The scalar number below q=.003 is .00828242 and the instantaneous positive slope is .448786. The ratio of number to slope is .01846 in tΓ units, larger than G240's .01257. As before, this ratio is not a prediction of a later maximum or a doubling. The archived cold number is 4.59 million times the finite Gibbs reference for this chart, and only 1.503% of the original Gibbs free-energy gap has dissipated. This extends the separation of local growth from full equilibration without settling receiving convergence or physical validity.

From `kinetics/`:

    export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
    python -W error one_to_two_q_first_receiving360_late_check.py results |
      cmp - results/one-to-two-q-first-receiving360-late-check-2026-11-29.json
    python -W error -m unittest test_one_to_two_q_first_receiving360_late_check
