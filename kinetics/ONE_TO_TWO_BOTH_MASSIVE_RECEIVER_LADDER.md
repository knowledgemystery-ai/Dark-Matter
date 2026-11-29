# Dual-mass receiving sensitivity: G180, G240, G360

Keep m_D/M=.9, the held thermal parent and the prescribed rest width unchanged. Regenerate the positive q/E event rule separately on G180 and G360, and compare with the exact original G240 O2 construction. Rebuilding the G240 arrays matches the original nodes, weights, and both energy means bit for bit. Each alternative has two time resolutions, exact terminal state, and independent paired-number, energy and cold/bulk signed-rate checks.

| Scalar μ/M | G180 late N | G240 late N | G360 late N | Cold absolute number sign .01→.02 |
| --- | ---: | ---: | ---: | --- |
| .001 | .009550057 | .010099607 | .010493243 | Decrease on each chart |
| .05 | .0002579300 | .0002580331 | .0002581067 | Increase on each chart |

For .001, the G180 and G360 late numbers are −5.44% and +3.90% relative to G240, far exceeding their time-refinement changes. For .05 the corresponding changes are −0.040% and +0.029%; the cold magnitude remains around 3.5×10⁻⁸ at .02. In both cases the absolute cold change and late direct cold derivative have the same sign on all three charts. Other moment cuts, more refinement, and the separate effects of receiving responses and quadrature changes cannot be inferred from this table alone. It is evidence of specific finite-grid signs, not of a converged spectrum or cosmological abundance.

Run `python -W error kinetics/one_to_two_both_massive_grid_cross.py .001 360 16000 --checkpoints scratch-checkpoints` for one chart. Validate the archived states via `python -W error kinetics/one_to_two_both_massive_grid_cross_receipt.py kinetics/results/both-massive-receiver-ladder-2026-11-29 kinetics/results/one-to-two-both-massive-fixed-flow-2026-11-29.json`.
