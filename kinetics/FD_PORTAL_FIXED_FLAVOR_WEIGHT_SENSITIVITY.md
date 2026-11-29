# How far does a two-bath null move when a flavor is reweighted?

Multiply the full FD electron or tau contribution by a chosen nonnegative weight in both timelike and elastic channels. Keep the vacuum propagator, width, species masses and charged-lepton bath temperatures fixed. This is an attribution intervention; a change to a physical coupling would generally also change the mediator width and cannot be read from this table. Each weighted model is evaluated on its own independently solved number or combined-heat null.

For a current (C(η,w)=\sum w_s C_s(η)), its local simple root satisfies
`dη_null/dw_s = −C_s(η_null)/(∂C/∂η)`.
The signed current of that flavor and the total local slope both matter. Check the derivative against centered ±1.5% weight changes, and solve the finite experiments with weight 0 or 2 using two independent integration rules. The weighted entropy identity remains valid since all weights are nonnegative.

| Visible temperature, dark/visible ratio | Change in number-null η after removing τ | Change in combined-heat-null η after removing τ |
| --- | ---: | ---: |
| .05 GeV, .8 | Not resolved (τ negligible) | Not resolved |
| .30 GeV, 1.2 | +.019230 | +.029562 |
| .68825 GeV, .8 | −.002570 | −.000865 |
| .68825 GeV, 1.2 | +.000361 | +.000122 |

Near .68825 GeV, large cancellation of net heat among flavors coexists with a relatively small shift of the heat zero when τ is removed. At .30 GeV and ratio 1.2 the shift is much larger, despite a smaller fractional contribution of opposing net flavor heat. The current divided by the local slope, not the fractional heat share alone, decides the response. At .05 GeV and ratio .8, removing electrons instead shifts the number root by +.064746. Refining the quadrature changes the finite roots by less than 2.4×10⁻⁸ in these controls.

Run `python -W error kinetics/fd_portal_fixed_flavor_weight_sensitivity.py kinetics/results/fd-portal-nonlinear-nullclines-2026-11-27.json.gz`. All results use the specified charged-lepton vacuum integrals; no physical lepton coupling is inferred.
