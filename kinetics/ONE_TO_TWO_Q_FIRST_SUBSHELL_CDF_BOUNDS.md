# Which late cold-spectrum differences survive sub-shell uncertainty?

The [matched receiving-grid experiment](ONE_TO_TWO_Q_FIRST_RECEIVING_FLOW.md) reports one estimate at each fixed physical cut by assuming constant occupation inside each shell. Here each half-open shell `[q_lo,q_hi)` instead has known nonnegative mass but unknown placement. The cumulative fraction at `q<cut` is bounded below by all mass in shells ending at or below the cut and above by all mass in shells starting strictly below the cut. Each bound is sharp within this support-only envelope; no sub-shell smoothness or prescribed first-moment reconstruction is assumed.

| Shells | q < .001: interval | q < .003: interval |
|---:|---:|---:|
| 150 | 51.325% to 70.196% | 95.5063% to 95.5130% |
| 180 | 50.366% to 66.930% | 96.5247% to 96.5299% |
| 240 | 47.711% to 60.827% | 97.0627% to 97.0658% |

The apparent increase at `q=.001` in the constant-occupation estimates is **not** established without sub-shell reconstruction. The mass-containing peak falls near the cut and the bounds overlap. In contrast, the intervals at `.003`, `.01` and `.1` are disjoint and ordered for both adjacent receiver pairs, so that shift is not a byproduct of the assumed sub-shell profile. This is not a correction to the archived total number, which is fixed by the shell masses, or a continuum limit.

From `kinetics/`:

    export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
    python -W error one_to_two_q_first_subshell_cdf_bounds.py results |
      cmp - results/one-to-two-q-first-subshell-cdf-bounds-2026-11-29.json
    python -W error -m unittest test_one_to_two_q_first_subshell_cdf_bounds
