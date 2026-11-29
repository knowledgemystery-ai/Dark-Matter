# Separate bulk-number and flavor-resolved entropy at finite FD forces

The charged-lepton portal has a single dark fugacity and a common thermal force, even when the net e, μ and τ currents differ. Use the exact positive secant weights from the independently pinned two-bath calculation, not an equilibrium linearization. For each flavor s write (J_s(E)=w_s(E) A(E)) with (A=2η+βE), weight (W_s=\int w_s), number flux (F_s), and weighted energy variance (v_s). Then
`Σ_timelike = Σ_s F_s²/W_s + β² Σ_s W_s v_s`.
With (F=\sum F_s) and (W=\sum W_s), the first term is exactly
`F²/W + Σ_s [F_s − (W_s/W) F]²/W_s`.
The four nonnegative contributions reported are those two terms, the within-flavor energy variance, and `β Q_elastic`. This is an orthogonal algebraic split of entropy, not four separately switchable reactions. In particular `Σ_s F_s²/W_s` is a lower bound if only the number fluxes and positive weights are known.

At the number null the bulk-number term is zero. At .30 GeV and hot-dark ratio 1.2, the opposing flavor number currents contribute 11.89% of the entropy and within-flavor energy variance contributes the rest. At the combined heat null of that state, the fractions (bulk number, flavor redistribution, within-flavor heat, elastic heat) are approximately (24.06%, 4.68%, 35.60%, 35.66%). Although the exact physical affinity ledger is `Σ=2ηF` at zero combined heat, this does not make the positive energy-spread and elastic components disappear.

At the .68825 GeV cold-dark combined heat null, within-flavor heat supplies 95.99%, direct elastic heat 3.06%, bulk number .91%, and flavor-number redistribution only .038%. This same state has substantial cancellation among **net heat** contributions from distinct flavors. Large heat counterflow does not imply a large redistribution contribution to entropy. All eighteen archived force points reclose the identity channel by channel and against `2ηF+βQ`. No thermal decoupling, physical rate normalization or cosmological result is inferred.

Reproduce with `python -W error kinetics/fd_portal_flavor_entropy_partition.py kinetics/results/fd-portal-nonlinear-nullclines-2026-11-27.json.gz`.
