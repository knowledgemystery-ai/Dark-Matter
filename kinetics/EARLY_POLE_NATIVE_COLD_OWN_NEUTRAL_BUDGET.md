# Own number neutrality still leaves a negative centered-energy transfer

Replay the [complete exact D2 and D4 partitions](EARLY_POLE_NATIVE_COLD_EXACT_PAIRED_BANDS.md), but evaluate each held chart at its **own** whole retained-band number-neutral test occupation (n_N=B_N/S_N), rather than at the earlier common n. Let (X) denote the (E-m) moment. The held scalar energy rate uses (nS_E-B_E), while the centered rate is (nS_X-B_X).

| Quantity at own number root | D2 | D4 |
|---|---:|---:|
| Number root (n_N) | (2.9089301952	imes10^{-9}) | (2.2993706580	imes10^{-9}) |
| Held number gain in ([1,3]	imes10^{-6}) | (5.11403	imes10^{-18}) | (2.94364	imes10^{-19}) |
| Held centered net | (-8.33603	imes10^{-26}) | (-5.50549	imes10^{-27}) |
| Centered net / gross inverse centered | −0.5103% | −0.7023% |
| Relative rise from (n_N) to centered neutral (n_X) | 0.5129% | 0.7072% |
| Relative rise from (n_N) to full energy neutral (n_E) | 53.430 ppb | 76.748 ppb |

The other four bands lose particles; together they exactly balance the lowest band, to floating-point residual below (1.2	imes10^{-31}). The positive centered contribution of that band is smaller than the sum of the losses above it. In each band, writing (mu_S=S_X/S_N) and (mu_B=B_X/B_N), the decomposition ((n S_N-B_N)mu_S+B_N(mu_S-mu_B)) gives the same direct centered net. Approximately 59.70% and 59.90% of the two full losses come from the term associated with redistribution of band number. The symmetric reference gives 59.79% and 60.01%; the within-band slope-vs-inverse mean-energy term is negative in every band. These percentages describe the chosen grouping, not a causal assignment.

The ordering (n_N<n_E<n_X) is checked both directly and using (n_E-n_N=(n_X-n_N)S_X/S_E), which retains the rest contribution without subtracting two large net energies. For a chart tested at (n_E<n<n_X), its held number and full scalar energy rates are positive while its centered rate is negative. These two intervals are chart-specific, disjoint, and not physical cooling trajectories or estimates of the actual occupation. No incomplete D8 data is used.

```bash
cd kinetics
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python -W error -m unittest test_early_pole_native_cold_own_neutral_budget
d=2026-11-28
python -W error early_pole_native_cold_own_neutral_budget.py results |
  cmp - "results/early-pole-native-cold-own-neutral-budget-$d.json"
```
