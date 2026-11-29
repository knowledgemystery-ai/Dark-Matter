# Test one phase-space-only remapping of the massive collision clock

The [fixed-width comparison](ONE_TO_TWO_MASSIVE_DONOR_FIXED_FLOW.md) holds the proper width fixed. To distinguish relative mass from the clock choice, add **one hypothetical** rate rule, without changing the vacuum kinematic or statistical kernels. At fixed mother mass M and common spin-summed squared amplitude, the two-body width is proportional to the common outgoing momentum, (p_*=(M/2)(1-r^2)) for a massless scalar and a donor of mass rM. See [PDG Kinematics, §49.4.2, Eq. 49.18](https://pdg.lbl.gov/2025/reviews/rpp2025-rev-kinematics.pdf). Thus the toy width ratio is (1-r^2), but a specified interaction need not have that mass-independent matrix element.

Replay the exact old 16,000-step trajectories and read intermediate steps at the width-rescaled clocks. Both full replays reproduce the independently packed terminal arrays bit for bit, and the intermediate number and energy ledgers reclose.

| r | Toy width ratio | N/T³ at physical reference tΓ₀=.01 | N/T³ at physical reference tΓ₀=.02 |
|---:|---:|---:|---:|
| .5 | .75 | .00234388087 | .00886351393 |
| .9 | .19 | .00943982714 | .00947804453 |

For .5 the early ratio to the massless original is 18.74 instead of 63.86 at equal prescribed widths, while for .9 it is 75.46 instead of 76.01. For .9 the two *rescaled* samples' cold numbers still increase (.00941430→.00942758); they probe tGamma=.0019/.0038, not the later .01/.02 interval whose cold count decreases. This is only a finite clock sanity check under one arbitrary amplitude assumption. It is not a physical prediction or a correction to the later fixed-width rate.

From `kinetics/`:

    export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
    python -W error one_to_two_massive_donor_phase_width_remap.py results |
      cmp - results/one-to-two-massive-donor-phase-width-remap-2026-11-29.json
    python -W error -m unittest test_one_to_two_massive_donor_phase_width_remap
