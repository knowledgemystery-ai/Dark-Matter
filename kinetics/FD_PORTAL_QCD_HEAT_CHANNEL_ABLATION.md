# Turn off elastic heat without turning off pair reactions

A [collision-off comparison](FD_PORTAL_QCD_WINDOW_SWITCH_OFF.md) showed that the two-bath charged-lepton model still evolves between visible temperatures of approximately 0.299 and 0.146 GeV. Here the model starts from the same combined trajectory endpoint at x=log(a/a_start)=1.20 as the earlier comparison. Unlike the all-collisions-off control, the ablated trajectory keeps the timelike FD number and energy moments and sets only elastic heat to zero. Initial temperatures, fugacity, scale factor, background EOS and total ledgers are matched.

This separates two questions. At each accepted combined state, direct subtraction of the timelike current from the combined current gives the local elastic contribution. It has zero direct number source and a nonnegative entropy source Q_el(1/T_visible−1/T_dark). Separately, comparing two evolved histories measures the indirect change in number, temperatures and entropy after the operator changes; it does not equal the local elastic source.

## Result

- From the same restart, the timelike-only run adds 0.02586875 of the original comoving count; the combined run adds 0.02584524. Elastic heat reduces the added count by 0.0909% indirectly, while producing exactly zero instantaneous number change at a matched state.
- The combined run adds 11.04% more total entropy over this interval than the timelike-only run. The instantaneous elastic share of entropy production on the combined trajectory varies from 6.71% to 11.02% across the sampled states. These are distinct ratios: the cumulative comparison includes the change in the timelike trajectory.
- The maximum matched-start BDF/Radau coordinate difference, using two phase-space orders, is 5.90e-9. Both trajectories close the comoving count, pressure-work, and entropy ledgers. The sign and heat/entropy identity of the separate elastic term are checked at every reported combined state.

## Reproduction

Use the [same normalized authors' EOS](FD_PORTAL_TABULATED_BATH_ENTROPY_AND_MODES.md) as in the earlier collision-off comparison. The input result and EOS are exact hash-checked prerequisites.

```sh
cd kinetics
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python -W error fd_portal_qcd_heat_channel_ablation.py eos-range.dat \
    results/fd-portal-qcd-window-switch-off-2026-11-29.json
```

The tabulated EOS is used only for the thermal background. This remains a finite vacuum charged-lepton calculation, without a hadronic reaction kernel, a physical decoupling claim, or a relic abundance inference.
