# Continuously redistribute only the parent shape in the closed control

The [instantaneous FD shape-only reset](ONE_TO_TWO_Q_FIRST_PARENT_MOMENT_RESET.md) held both daughter spectra fixed. This run instead repeats the same active-cell FD projection after each collision substage and the final stage combination, using the current parent number and energy. It retains capacity and both closed number relations; there is no external refill. The closed entropy grows at the written checkpoints, and the final parent projection is idempotent to (4×10^{-16}) in occupation. This is a numerical limiting experiment, not a calibrated elastic scattering model.

| tΓ | Closed without projection | Projected at current parent N/E | Held parent |
|---:|---:|---:|---:|
| .01 | .0001247010740 | .0001246284279 | .0001251039893 |
| .02 | .0035861391715 | .0038930764557 | .0065972749199 |

At .02 the projected trajectory gives **8.56%** more scalars than the original closed evolution and recovers **10.19%** of that finite-time gap to the held case. At .01 it is slightly below the original closed case. This result illustrates why an instantaneous same-state test cannot be promoted to a finite-time correction. The relative change across the two time schedules is (7.71×10^{-7}) at .02. Finite projection errors accumulate: the finer trace's absolute closed energy drift is (1.18×10^{-11}), and both count drifts are below (4.5×10^{-12}). These are negligible for the measured change, not claims of bitwise moment preservation.

The parent energy/number control does not refine the G180 daughters or describe cosmological scattering. See the distinct [external refill](ONE_TO_TWO_Q_FIRST_PARENT_REFILL.md) intervention when parent number and energy are deliberately supplied.

From `kinetics/`:

    export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
    d=2026-11-29
    python -W error one_to_two_q_first_parent_moment_flow_receipt.py \
      "results/q-first-moment-flow-$d" "results/one-to-two-q-first-live-parent-flow-$d.json" --packed |
      cmp - "results/one-to-two-q-first-parent-moment-flow-$d.json"
    python -W error one_to_two_q_first_parent_moment_flow.py 16000 \
      "results/one-to-two-q-first-live-parent-static-$d.json" /tmp/dm-parent-moment-resume
    python -W error -m unittest test_one_to_two_q_first_parent_moment_flow
