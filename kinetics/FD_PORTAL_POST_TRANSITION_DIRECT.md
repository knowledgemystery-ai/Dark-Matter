# Below the transition: direct exchange remains nonzero

Continue the [combined-channel FD history](FD_PORTAL_QCD_WINDOW_SWITCH_OFF.md) from its exact x=log(a/a_start)=2.16 checkpoint to x=3.456. This is the same fixed charged-lepton vacuum model, with the authors' tabulated visible equation of state and no hadronic or extra plasma reaction channel.

The visible bath cools from 145.50 to 47.67 MeV. The dark comoving count rises by 0.015282 of its original x=0 value, or 1.342% of the count at the restart. The sampled net addition rate falls from 0.024885 to 0.0018565 of the original count per unit x. The dark reduced chemical potential changes sign in the interval; neither the sampled number source nor heat is zero at the surrounding outputs. Sampled heat and entropy production remain positive throughout the reported outputs.

A separately inverted, collision-off thermodynamic chart is used only as a local source comparator from the same restart. At the last state it gives a net source of 0.0018629, about 0.34% larger than the self-consistent value at that x. No integrated passive or remaining-positive ceiling is inferred from this local comparison. The [positive production budget](FD_PORTAL_POSITIVE_TAIL_BUDGET.md) is a separate conditional inequality and does not cover inverse losses.

Two independent timelike/elastic meshes and BDF/Radau agree to 1.60e-8 across saved coordinates. The separately inverted extensive formulation agrees to 1.02e-10 on comparable coordinates and retains the original comoving number, pressure-work and entropy ledgers. A numerical fall in the rate over this finite span is not a proof of net freeze-out or a relic abundance prediction.

Use the same normalized authors' EOS and exact restart receipt as in the previous control:

```sh
cd kinetics
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python -W error fd_portal_post_transition_direct.py \
 eos-range.dat results/fd-portal-qcd-window-switch-off-2026-11-29.json
```
