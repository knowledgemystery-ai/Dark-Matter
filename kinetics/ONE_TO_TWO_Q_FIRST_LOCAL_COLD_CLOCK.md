# The archived cold number still has a positive resolved-bin slope at .02

[Yin, JHEP 05 (2023) 180, §§3.3–3.4](https://doi.org/10.1007/JHEP05(2023)180) distinguishes feedback-limited burst saturation from full thermal equilibration. The [interior Gibbs comparison](ONE_TO_TWO_Q_FIRST_GIBBS_REFERENCE.md) tests the latter, not the former. This test calculates the instantaneous scalar slope of the original uncapped common-event operator on each exact archived ξ=.99 endpoint. It does not infer the subsequent trajectory or compare the original paper’s different starting population directly.

Let (B) be scalar number below q=.003 computed with the same constant-occupation fractional shell rule as the archived receiving comparison. Retain the actual scalar and donor states; project the signed event derivative into the receiving cells and cross-check with the native RHS and direct event sum.

| Receivers | B | dB/d(tΓ) | B / (dB/d(tΓ)) |
|---:|---:|---:|---:|
| 150 | .00486935 | 1.16898 | .004165 |
| 180 | .00636817 | .893084 | .007131 |
| 240 | .00757333 | .602662 | .012566 |

Dropping or including the entire signed slope of the one cell cut by q=.003 changes the projected number slope by less than 3.1e−5 absolute on all three charts; the direct momentum event cut agrees as well. This sign test is not a bound on unresolved sub-shell transport. Positive slopes show that the reported cold number is not locally stationary at this recorded clock on any of these charts. Even this instantaneous relative slope varies by a factor of about three. Its inverse is only a local diagnostic, not a prediction of a doubling, a later onset or cutoff, or a continuum or cosmological timescale.

From `kinetics/`:

    export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
    python -W error one_to_two_q_first_local_cold_clock.py results |
      cmp - results/one-to-two-q-first-local-cold-clock-2026-11-29.json
    python -W error -m unittest test_one_to_two_q_first_local_cold_clock
