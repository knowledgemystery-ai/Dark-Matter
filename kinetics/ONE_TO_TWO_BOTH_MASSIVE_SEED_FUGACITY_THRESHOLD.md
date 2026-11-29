# A chemical deficit can open a gain mode without changing the seed temperature

The parent remains thermal at unit temperature and zero chemical potential. Give the initial daughter fermion a nonpositive chemical potential −ν in parent-temperature units. The frozen gain integrand becomes (f(E)-f((E-e+\nu)/\xi)). For a fixed scalar q the parent-energy interval is symmetric before the upper cutoff about (E_c=M e_\star e/\mu^2). The local central threshold is `ξ_c(q) = 1 − (e−ν)/E_c`. For ν≥0 this decreases with e, so its maximum is at q→0. If ν≤μ, which covers the nonpositive-gain region, then ξ_c(q)≤1.

At ξ_c the Fermi arguments are symmetric about E_c; the daughter arguments are farther from E_c. Convexity gives a nonpositive integrated difference, and removing only the upper part cannot increase it because any removed above-center contributions were positive. If the cutoff reaches below the center, all included contributions are nonpositive. Increasing ξ further reduces gain. At q→0 the interval collapses and its normalized gain is positive exactly when the inequality is reversed. For the two masses used here the collapsed parent energy is inside the cutoff. Therefore at fixed ξ≥ξ₀ the exact onset deficit is
`ν_local = μ − (1−ξ) (M e★/μ)`,
with strict positivity requiring ν>ν_local. At equal temperatures this reduces to ν_local=μ. The event-level allowance is obtained separately by minimizing e/E−ν/E over the parent support. At backward emission the maximum of (p_* P/M+ν)/E is at P=min(P_max,M p_*/ν), with P=P_max for ν=0.

For fermion .9M and scalar .05M:

| ξ | First event deficit ν/T | Local integrated deficit ν/T | Initial donor density change at local threshold |
| --- | ---: | ---: | ---: |
| .98 | Already allowed at zero | .001150 | −.1070% |
| .99 | .0025981 | .0030750 | −.2831% |
| 1 | .0050000 | .0050000 | −.4553% |

At ξ=.99 even a sub-percent change in total seed density can matter for the sign of the **initial** gain. This is a statement about one explicitly prescribed Fermi family and held thermal mother, not a conclusion that moderate depletion creates a finite cold burst or occurs in the physical model. The archive records an independent q scan and the strict near-zero-q sign just above or below the analytic threshold. Run `python -W error kinetics/one_to_two_both_massive_seed_fugacity_threshold.py`.
