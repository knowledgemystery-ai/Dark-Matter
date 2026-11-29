# A collision-off control across the tabulated EOS transition

Start both trajectories at the exact archived combined-channel endpoint at log(a/a_start)=1.20. The live trajectory keeps direct timelike number/heat and elastic heat, with no rate interpolation. The second trajectory intentionally sets all collision terms to zero. In both, the visible background is the same thermodynamically consistent Saikawa–Shirai equation of state. The starting visible temperature is about 0.299 GeV; the final comparison is at log(a/a_start)=2.16. Model reactions remain vacuum charged-lepton only despite the transition in the background EOS.

The frozen path is checked independently by solving for fixed visible entropy and fixed dark number and entropy, all in comoving units. An additional comparison evaluates the same collision operator on this frozen path without feeding it back into temperatures or fugacity. This passive integral asks whether states kept artificially collisionless would have continued to exchange number and energy. It is not the same as the live late production or a replacement for solving the coupled equations.

## Result

The live visible temperature falls from 0.29906 to 0.14550 GeV. Over this interval the live comoving dark count increases by 2.5845% of the original x=0 count, or 2.322% of the count at the restart. The switched-off count does not change. The terminal live source is still 0.02489 of the original count per unit log(a/a_start), and the live temperature of the dark bath is about 0.8465% above the switched-off value. The cumulative added total entropy is 2.296e-4 of its original value.

Passive replay on the collision-off path predicts an integrated count increment of 0.02622 of the original count, about 1.44% more than the self-consistent increment. It also overestimates the added entropy by 4.47%. Both rule changes of the passive integral are smaller than these differences. This quantifies the distinction between continued source activity and feedback in this finite interval.

The BDF and Radau runs use independent phase-space quadratures. Their maximum reported coordinate gap is 1.08e-8, including the temperature-force column. An extensive-coordinate Radau run independently inverts visible energy and dark number and energy. It agrees with the fine intensive history to 2.02e-11 across their seven comparable reported columns. The exact collision-off entropy chart agrees with its independent numerical evolution to 1.72e-10.

## Reproduction

Use the [authors' central EOS](https://member.ipmu.jp/satoshi.shirai/DM2020/eos2020.dat). Follow the normalization in [the earlier tabulated-bath control](FD_PORTAL_TABULATED_BATH_ENTROPY_AND_MODES.md). The retrieval is not redistributed. The input EOS and archived initial trajectory both have exact SHA-256 checks. Run:

```sh
cd kinetics
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
prior=results/fd-portal-direct-expansion-096-120-2026-11-28.json
python -W error fd_portal_qcd_window_switch_off.py eos-range.dat "$prior" > /tmp/portal-direct.json
python -W error fd_portal_qcd_window_extensive.py integrate eos-range.dat "$prior" > /tmp/portal-extensive.json
python -W error fd_portal_qcd_window_extensive.py compare /tmp/portal-direct.json /tmp/portal-extensive.json
```

This is a finite comparison against an intentionally switched-off baseline. No freeze-out date, hadronic reaction rate, or physical relic abundance follows from either trajectory.
