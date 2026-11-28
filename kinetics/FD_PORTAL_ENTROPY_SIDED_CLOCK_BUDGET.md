# Paying by expansion-clock width changes the hot/cool comparison

Replay the [side-specific Gram archive](FD_PORTAL_ENTROPY_FINITE_SIDED_THRESHOLD.md) and its [uniform parent](FD_PORTAL_ENTROPY_FINITE_RANK_THRESHOLD.md). On the unchanged two-dimensional carried trajectory the hot and cool excess matrices are (R_h,R_c); their clock durations are (a_h,a_c). The generalized ratio (v^	op(R_h/a_h)v/[v^	op(R_c/a_c)v]) ranges from **0.18742 to about 76.51** over nonzero carried directions. The range straddles one on both numerical settings. Thus neither side's excess dominates per unit clock for **every** direction.

For one specific optimization, let (d_h,d_c) be fractional suppressions, constant on their respective sides, and charge the area (a_hd_h+a_cd_c) in expansion-clock units. The earlier single-side thresholds give near-neutral endpoints at (d_h=0.05947005) or (d_c=0.22508848). Their costs are (1.55136	imes10^{-5}) and (1.80071	imes10^{-5}), respectively. The hot-only solution uses **13.85% less area**.

The hot-only boundary also minimizes this cost among *any mixture of the two allowed constant suppressions*. Take the neutral direction (v) from that endpoint and let (D=H+R_h+R_c). Removing all positive directions requires removing at least (v^	op Dv) in that direction. The hot per-clock removal in this particular direction is 1.16073 times the cool removal, so no mixture can cost less than (v^	op Dv/[v^	op(R_h/a_h)v]). The archived hot-only boundary attains that lower bound numerically. A slightly stronger suppression gives strict contraction. This certificate is for the chosen two-knob objective on the same fixed held tangent, not an optimization over arbitrary time profiles, a modified physical EOS, or a stability claim.

```bash
cd kinetics
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python -W error -m unittest test_fd_portal_entropy_sided_clock_budget
d=2026-11-28
python -W error fd_portal_entropy_sided_clock_budget.py results |
  cmp - "results/fd-portal-entropy-sided-clock-budget-$d.json"
```
