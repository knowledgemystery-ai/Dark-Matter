# Release only the parent direction at a held-parent archived state

The [closed parent admission](ONE_TO_TWO_Q_FIRST_LIVE_PARENT_STATIC.md) gives an exact signed parent derivative at any original scalar/donor state. Start the parent at its initial nodal FD in the exact .01 and .02 archived G180 states. Compute the instantaneous parent direction from the same conserved collision extent, then freeze the scalar and donor in the derivative of the scalar event rate. This retains the complete nonlinear statistical factor evaluated at the archived state; it does not integrate any trajectory.

For parent occupation (a), donor occupation (c), boson occupation (b), the event derivative with respect to (a) is (w(1+b-c)). The logit interpolation of the parent supplies the other chain-rule factor. Two centered finite-difference spacings recheck each integrated derivative without leaving the physical interval. The other species' derivative terms are **not** included.

| Clock | Parent shells | Original instantaneous total slope | Parent-only directional derivative of total slope | Formal local ratio (-J/D_AJ) |
|---:|---:|---:|---:|---:|
| .01 | 216 | .01923 | −.01695 | 1.135 |
| .02 | 144 | .90432 | −525.71 | .001720 |
| .02 | 216 | .90432 | −537.08 | .001684 |

Nearly all of the late directional response is due to direct q < .003 events. This shows sensitivity to parent redistribution despite small globally integrated parent burden. The local ratio is neither a predicted shutdown time nor an external refill rate. The parent, donor and scalar all change on a live trajectory, which must be checked separately.

From `kinetics/`:

    export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
    python -W error one_to_two_q_first_parent_feedback_tangent.py results |
      cmp - results/one-to-two-q-first-parent-feedback-tangent-2026-11-29.json
    python -W error -m unittest test_one_to_two_q_first_parent_feedback_tangent
