# Fixed-node cross: receiving response versus event quadrature

Move each exact G240 dual-mass event to G360 receiving energy means without changing its parent/scalar/fermion energy, scalar momentum, quadrature weight or fixed parent occupation. The six arrays are checked byte for byte. Compare with the exact original G240 run and with the separately regenerated G360 event calculation. This disentangles the two simultaneous changes in the receiving ladder.

| Scalar μ/M | G360 with G240 events: relative late N change from G240 | Regenerate events on G360: additional relative late N change |
| --- | ---: | ---: |
| .001 | +3.89345% | +.003934% |
| .05 | −.008434% | +.036949% |

For .001 the late integrated count is clearly more sensitive to how the chart receives each collision than to event regeneration on that receiver. The .05 overall count shifts are small in both comparisons. Its cold absolute q/T<.003 late count shifts −1.062% on transfer and then +.998% on regeneration, so an apparently tiny combined difference does not mean that these individual effects are equally tiny. In all four tested frozen-node clock pairs, the .001 cold count decreases over the interval and the .05 cold count increases. The direct event-cut derivative retains these signs at .02. This does not establish broadband spectrum convergence or a physical abundance.

Run `python -W error kinetics/one_to_two_both_massive_fixed_events_grid360.py .001 16000 --checkpoints scratch-checkpoints`. Run `python -W error kinetics/one_to_two_both_massive_fixed_event_receipt.py kinetics/results/both-massive-fixed-event-g360-2026-11-29 kinetics/results/one-to-two-both-massive-fixed-flow-2026-11-29.json kinetics/results/one-to-two-both-massive-receiver-ladder-2026-11-29.json` for the archive validation.
