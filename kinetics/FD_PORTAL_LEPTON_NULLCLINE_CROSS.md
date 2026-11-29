# What cancels at the summed FD portal nullclines?

Use the archived total number and timelike heat roots of the charged-lepton vacuum vector portal. Separately integrate e, μ and τ, with full FD blocking and the same spin correlations. The two-bath temperatures and dark fugacity remain common to all channels. No hadronic species, elastic transfers, medium effects or cosmology are added.

Write (J_s(E)=w_s(E)(2η+βE)), with the exact nonnegative secant weight obtained from the finite forward-minus-reverse factor, including its zero-affinity limit. For each species let (W_s), (m_s) and (v_s) denote its weight, mean energy and energy variance. With (m) their pooled mean, put
`V_within=Σ W_s v_s`, `V_between=Σ W_s (m_s−m)^2`.
At total number zero the remaining heat is exactly (β(V_{within}+V_{between})). At total timelike heat zero the remaining number rate is exactly (-β(V_{within}+V_{between})/m). These identities are at the **finite** force point; the equilibrium FD moment split is their zero-affinity limit. Separate positive entropy in each flavor is verified against its number/heat sum.

- At (T_{SM}=.05) GeV and (T_D/T_{SM}=.8), the summed number vanishes with positive electron and negative muon contributions (the tau contribution is tiny). About 22.4% of the summed unsigned number activity remains as nonzero **flavor net rates**, which cancel one another in the total. Each flavor still carries heat toward the colder dark bath at this point.
- At .30 GeV and (T_D/T_{SM}=1.2), the electron and muon number currents are negative, the tau current is positive, and the between-flavor term accounts for 11.89% of the finite conditional heat at number null. At .68825 GeV it is below .040% at both tested displacements.
- At equilibrium, the between-flavor part of the number/heat tangent separation is 2.11% at .05 GeV and 8.29% at .30 GeV. It is much smaller at .68825 GeV and 1.5 GeV. Most of the separation in these controls comes from the energy spread **within** channels, not merely different lepton thresholds.

Refining the positive integration rule checks the complete directional moments and separately records differences relative to each flavor's unsigned activity. The tau tail at .05 GeV is so small that an aggregate convergence check would not be meaningful for that channel on its own. The archive does not infer any freeze-out, bulk abundance, or flavor-dependent couplings. Reproduce with `python -W error kinetics/fd_portal_lepton_nullcline_cross.py kinetics/results/fd-portal-nonlinear-nullclines-2026-11-27.json.gz`.
