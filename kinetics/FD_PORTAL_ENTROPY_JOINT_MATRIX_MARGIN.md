# Shared held contraction margin at a tight finite clock budget

Use the two previously archived dimensionless normalized matrix
integrations. Choose **one** eight-control suppression vector d for
both settings. Impose the adjacent-variation cap 16 and the smaller of
their previous 1.0001-times-unrestricted feasible clock ceilings.
Maximize the shared additive symmetric-form margin ρ certified by

    H_s + sum_i (1-d_i) R_(s,i) + ρ I ≼ 0, for BOTH stored settings s.

This is a new common-vector calculation, not the looser collection
of individually optimized profiles. It is also not a model of the
continuously integrated trajectory's error.

For an active carried direction v in setting s, the positive-margin
condition implies G d − (vᵀv)ρ ≥ b. The floating solver selects these
directions. Combining the necessary inequalities with nonnegative
multipliers and the paired variation and clock-area inequalities
gives q·d − rρ ≥ t. The box 0≤d_i≤1 and 0≤ρ≤1 implies the exact upper
bound ρ ≤ sum(max(q_i,0)) − t + max(1−r,0). Recompute all quadratic
forms and multipliers as exact rational values of the archived
binary inputs. The lower endpoint comes from a shared control with
two strictly negative rational Sylvester checks.

The maximum common margin lies in
[1.6104725318213645, 1.6104776430507542] × 10⁻⁶. The checked profile
mainly suppresses adjacent intervals 3 and 4 (about 0.6521 and
0.5867), with used area 1.5485083830917284 × 10⁻⁵ below the common
ceiling 1.5485083831599013 × 10⁻⁵. The observed spectral distance
between the two suppressed normalized forms is 1.653 × 10⁻¹⁰,
about 9,740 times smaller than the certified lower margin. At this
one profile, any convex mixture of these two matrices has the same
verified margin lower bound. A symmetric perturbation of spectral
norm below that bound also preserves negativity for these fixed
normalized forms. This statement does not establish that the
unknown continuum or physical errors are in that set.

From kinetics/:

    export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
    python -W error fd_portal_entropy_joint_matrix_margin.py results |
      cmp - results/fd-portal-entropy-joint-matrix-margin-2026-11-28.json
    python -W error -m unittest test_fd_portal_entropy_joint_matrix_margin
