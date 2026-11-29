# Refine the small closed heavy-scalar cold-rate reversal

Keep the .05 scalar, .9 fermion, 216-shell closed mother and prescribed width. Move both daughter receivers from G240 to G360, first with the exact old events and then with regenerated G360 events. Require independent two-count and actual total-energy ledgers and two timesteps. The previous G240 result had a small negative .02 derivative after positive production at .0175; a small derivative could be vulnerable to chart or quadrature changes.

At the finer time step the corresponding q/T<.003 derivative pairs at .0175 and .02 are:

| Event representation on G360 | Projected derivative .0175 → .02 | Direct event-cut derivative .0175 → .02 |
| --- | --- | --- |
| Fixed G240 | +1.278×10⁻⁷ → −9.958×10⁻⁹ | +1.317×10⁻⁷ → −6.734×10⁻⁹ |
| Regenerated on G360 | +1.293×10⁻⁷ → −1.209×10⁻⁸ | +1.285×10⁻⁷ → −1.236×10⁻⁸ |

Both definitions retain the signed reversal, though their negative magnitudes differ noticeably. Total scalar production remains positive. Closure reduces late bulk N by only about .297% relative to each same-G360 held case, and shifts the cold count more strongly. For the refined chart, the exact shell support alone certifies a **positive** cold increment over [.01,.02], at least 1.27×10⁻⁹ on the frozen event chart and 1.42×10⁻⁹ on the regenerated chart. That finite-window statement coexists with the small negative derivative at the upper endpoint. The wider G240 support intervals cannot by themselves certify the same finite-window increment.

Run `python -W error kinetics/one_to_two_both_massive_closed_grid360.py fixed 16000 scratch-checkpoints` or `regenerated`. Validate all archived samples using `python -W error kinetics/one_to_two_both_massive_closed_grid360_receipt.py kinetics/results/both-massive-closed-g360-2026-11-29 kinetics/results`. These are discrete chart controls, not a continuum rate estimate or a cosmological history.
