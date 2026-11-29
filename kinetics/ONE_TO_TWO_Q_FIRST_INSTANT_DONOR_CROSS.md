# Measure local fermion feedback without changing the scalar state

The [continuum frozen-daughter clock](ONE_TO_TWO_Q_FIRST_CONTINUUM_FROZEN_CLOCK.md) changes both the daughter treatment and the receiving discretization. Here, for each exact archived q/E and split-angle solution, keep the scalar occupation, numerical nodes, moment deposition and parent bath unchanged. Re-evaluate its instantaneous scalar rate after replacing only the daughter by its original projected FD profile. No new time integration takes place.

The separated event differential is `-w (a + f_phi) (f_chi_now - f_chi_initial)`. It closes independently against the difference of two numerical collision evaluations, including both forward Pauli suppression and the inverse reaction. The archived full signed global rate is reproduced before interpreting the counterfactual.

| Clock | Current rate, q/E | Rate with original daughter, same scalar, q/E | q/E rate reduction | Split-angle rate reduction |
|---:|---:|---:|---:|---:|
| .01 | .0192319 | .0195519 | 1.64% | 1.64% |
| .02 | .904317 | 5.503881 | 83.57% | 83.60% |

At .02, about 99.988% of the signed reduction is from events with direct scalar momentum q < .003. No positive differential events were observed in the stored states. Thus the evolving fermion population strongly suppresses instantaneous production at this particular later scalar state even without a grid change, while the net source remains positive. This is not the effect on total yield over the interval and is not a general monotonicity claim for arbitrary states.

From `kinetics/`:

    export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
    python -W error one_to_two_q_first_instant_donor_cross.py results |
      cmp - results/one-to-two-q-first-instant-donor-cross-2026-11-29.json
    python -W error -m unittest test_one_to_two_q_first_instant_donor_cross
