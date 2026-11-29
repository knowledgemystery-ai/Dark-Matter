# Net zero heat can hide substantial charged-lepton exchange

At the archived root of the *combined* heat current, resolve both timelike annihilation/inverse annihilation and spacelike elastic scattering into e, μ and τ for the same two full-FD thermal baths. Use the same dark chemical potential in every charged-lepton channel. Direct elastic heat flows toward the cooler bath in each of the six states. The sum of timelike heat flows in the opposite direction and cancels it. The full heat current closes to roundoff relative to the retained unsigned integrals.

Individual flavor totals need not vanish. Define the unresolved-flavor fraction as
`Σ|Q_timelike,s+Q_elastic,s| / [Σ|Q_timelike,s|+Σ|Q_elastic,s|]`.
Near .68825 GeV, its value is 55.4% for T_dark/T_visible=.8 and 42.0% for 1.2. Electrons and muons share one net heat sign and tau has the opposite sign. At .05 GeV the same fraction is only about 2.7–3.0%. These fractions refer to net flavor terms at one fixed force, not to arbitrary cross sections or event counts.

The positive combined entropy ledger at heat zero is `2ηF`, the chemical contribution; `βQ_combined=0`. Elastic collisions still produce entropy, accounting for about half at .05 GeV and only 1.22–3.06% in the .68825 GeV examples. Zero **net** heat is therefore not thermal equilibrium or absence of heat traffic. The exact archive also records every flavor current and its independent elastic refinement check.

Reproduce with `python -W error kinetics/fd_portal_combined_lepton_heat_null.py kinetics/results/fd-portal-nonlinear-nullclines-2026-11-27.json.gz`. This is the timelike-plus-elastic charged-lepton vacuum model; no hadronic, medium or expanding-universe inference is made.
