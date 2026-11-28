# Isolate receiving-grid sensitivity with fixed q/E event nodes

The [chart-adapted static probe](ONE_TO_TWO_Q_FIRST_SHELL_PROBE.md) changes both momentum shells and q/E partition breakpoints. To separate those changes, independently construct a 240-shell event anchor (81,046 positive points) and a 480-shell anchor (318,056 points). Within each anchor reuse the exact direct momenta, parent energy, bath and event weights on each receiver. Recalculate only receiver interpolation, deposition and the reconstruction of the same projected FD fermion profile. Verify the event digest, number and energy ledgers, detailed balance and the quantum boundaries for every receiver.

The static observable is the height of the uniform scalar directional response versus the continuous frozen-daughter peak. It is not an eigenvalue, nonlinear trajectory or a fit to a cosmological growth rate.

| Receiver shells | Fixed G240 anchor: peak height error | Fixed G480 anchor: peak height error |
|---|---:|---:|
| 150 | −15.53% | −15.45% |
| 180 | −9.87% | −10.40% |
| 240 | −6.11% | −6.10% |
| 360 | +6.46% | −0.85% |
| 480 | not used | −1.56% |

With unchanged G480 event nodes, substantial static receiving dependence remains. The direct pre-receiving source at `q<.001` is identical within each anchor (relative error −1.45e−6 and −9.20e−8 respectively). Thus passing the direct source gate does not constrain the response peak. The G240 anchor overshoots on the finer G360 receiver whereas the G480 anchor does not, so fixed nodes alone are not sufficient: the event anchor must also be dense enough for the receiver. The peak position and height need not converge monotonically. These checks do not establish convergence of the later finite flow.

From `kinetics/`:

    export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
    python -W error one_to_two_q_first_frozen_node_probe.py |
      cmp - results/one-to-two-q-first-frozen-node-probe-2026-11-28.json
    python -W error -m unittest test_one_to_two_q_first_frozen_node_probe
