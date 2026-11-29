# Matched-time controls with a massive fermion daughter

Using the [separate-energy conservative stage](ONE_TO_TWO_MASSIVE_DONOR_EVENT_STAGE.md), evolve the massless scalar with a fermion of mass .5 or .9 times the parent mass. Keep the original fixed parent, daughter temperature ratio ξ=.99, G180 momentum representation and prescribed rest width. The change of mass affects both the kinematics and the initial massive FD donor at the same ξ. This is not a mass-only matrix-element calibration. The true rest width may differ substantially, especially near threshold.

| (m_D/M) | Scalar N/T³ at .01 | Scalar N/T³ at .02 | Ratio to massless at .01 / .02 |
|---:|---:|---:|---:|
| 0 | .00012510399 | .00659727492 | 1 / 1 |
| .5 | .00798904420 | .00905008424 | 63.86 / 1.3718 |
| .9 | .00950855925 | .00955563949 | 76.01 / 1.4484 |

The early difference is much larger than the late difference at these two particular fixed clocks. At (m_D/M=.9) the number below q=.003 falls from .00938014 to .00931006 (−.747%), even as the total grows. The signed late cold derivative is negative in both receiving and direct momentum accounting, while the total derivative stays positive. At .5 the same cold number and derivative are still increasing. This excludes treating a bulk increase as evidence that every cold band is increasing, but it does not locate a maximum or establish continuum behavior.

At .02 the 8,000/16,000 step differences are (8.83×10^{-8}) and (2.97×10^{-6}) relative for the two massive cases. The independently reclosed energy errors remain below (7×10^{-15}) absolute, both number increments agree, and no limiter acts. Receiving, modeled width and cosmological uncertainties remain open.

From `kinetics/`:

    export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
    d=2026-11-29; old=2026-11-28
    python -W error one_to_two_massive_donor_fixed_flow_receipt.py .9 \
      "results/massive-donor-90-$d" "results/one-to-two-q-first-flow-$old.json" \
      "results/one-to-two-two-geometry-late-$old.json" --packed |
      cmp - "results/one-to-two-massive-donor-90-fixed-flow-$d.json"
    python -W error one_to_two_massive_donor_late_clocks.py results |
      cmp - "results/one-to-two-massive-donor-late-clocks-$d.json"
    python -W error -m unittest test_one_to_two_massive_donor_fixed_flow
