# A conditional ceiling on positive late production

Retain the charged-lepton vacuum model and the full finite-width invariant kernel. The positive visible-to-dark number channel is bounded at each event by dropping inverse reactions and both dark final-state blocking factors and replacing the visible Fermi factors with their Maxwell–Boltzmann upper envelopes. At fixed invariant energy E the remaining boost integral is T K₁(E/T). Integrating this with the exact lepton thresholds and multiplying by two for the dark pair gives B(T), an upper bound on the positive dark count source. No assumption about the dark distribution enters this local inequality.

If the visible bath is cooling with nonnegative net heat flowing into dark throughout an interval, its comoving entropy never increases. With T the visible temperature, s_v and c_v its entropy density and heat capacity, and H_v the Hubble rate obtained by retaining only the visible energy, the actual cooling speed is at least 3 T s_v/c_v and H≥H_v. Therefore:

```text
positive additions / N₀ ≤ S_v,anchor/(3 N₀) × ∫ B(T) c_v/(T s_v² H_v) dT ,
```

provided the visible comoving entropy at the start of the interval does not exceed S_v,anchor. Use the exact x=2.16 checkpoint for that entropy cap. With the full H at the checkpoint, the local positive derivative is bounded by 0.031887 of the original count per log a; the archived live rate is 0.024885.

Rounded upward, the conditional budgets in original-count units are 0.01886 from 145.5 to 50 MeV, 8.64e-4 from 50 to 10 MeV, 1.63e-4 from 30 to 10 MeV, and 3.99e-5 from 20 to 10 MeV. The 50 to 10 MeV value is about 0.076% of the count at the x=2.16 restart. The code splits both temperature and invariant-energy integration at physical or table features and compares independent orders. Above E_c≥2V it bounds the explicit invariant tail with a polynomial times exp(−E/T), using K₁(y)≤sqrt(π/(2y)) exp(−y)(1+3/(8y)). The inequality follows by bounding sqrt(2u+u²) by sqrt(2u)(1+u/4) in the [integral representation](https://dlmf.nist.gov/10.32#E8) with u=t−1. A numerically underflowed tail is not interpreted as an exactly vanishing contribution.

**The heat-sign condition is not certified below the accepted live history.** These numbers bound positive production only on intervals satisfying the stated conditions; they do not bound inverse loss, certify net freeze-out, or predict an abundance. If the heat direction is uncertain, use the local positive bound along the actual trajectory instead of the temperature-only budget.

Use the normalized authors' EOS and exact result from the [collision-off comparison](FD_PORTAL_QCD_WINDOW_SWITCH_OFF.md):

```sh
cd kinetics
OPENBLAS_NUM_THREADS=1 python -W error fd_portal_positive_tail_budget.py \
  eos-range.dat results/fd-portal-qcd-window-switch-off-2026-11-29.json
```
