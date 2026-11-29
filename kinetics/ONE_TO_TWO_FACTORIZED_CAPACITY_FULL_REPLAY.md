# Reproduce the entire archived later interval with the factorized stage

The [short stage audit](ONE_TO_TWO_FACTORIZED_CAPACITY_AUDIT.md) did not establish a complete endpoint. Start from the exact archived q/E G180 state at tΓ=.01 and keep the event rule, grid, donor and h=1.25e−6 unchanged. The standalone factorized stage reproduces the archived tΓ=.02 number after 8,000 full steps to 4.44e−16 relative. The scaled maximum terminal state difference is 2.06e−15; paired number and independent source-energy ledgers close to 2.62e−14 and 1.08e−15 respectively. No limiter activity was needed on this finite interval.

This check is for one fixed receiving grid and archived trajectory. It qualifies the alternative implementation for further independent resolution tests, not a claim of a continuum solution or improved physical model. Elapsed time is retained in the raw trace for provenance, not compared byte for byte on replay.

From `kinetics/`:

    export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
    python -W error one_to_two_factorized_capacity_full_replay.py results
    python -W error -m unittest test_one_to_two_factorized_capacity_full_replay
