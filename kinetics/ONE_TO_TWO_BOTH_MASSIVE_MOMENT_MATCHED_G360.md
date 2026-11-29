# Challenge the warm-seed contrast on a regenerated G360 receiver

Repeat the two nonthermal donor redistributions at fixed masses, held mother, and prescribed width. Regenerate the G360 donor/scalar energy receivers and the positive q/E events there. Refit and match both initial donor moments *on that chart*. As on G240, the two packets preserve all of their initial cold q/T<.003 events, but change different warm bands. Each trajectory has two time resolutions and exact checked count/energy ledgers.

| Warm packet | Late held bulk N at G240 | At G360 | Late held cold N at G360 |
| --- | ---: | ---: | ---: |
| Wide | .0004857962 | .0004898973 | 6.0810×10⁻⁹ |
| Alternate | .0002697759 | .0002697344 | 3.4362×10⁻⁹ |

The bulk wide-to-alternate ratio is 1.8162 on G360 versus about 1.801 on G240. Regenerating G360 changes the wide bulk count by +.844% and the alternate by −.0154%. On G360 both induced histories still give very small cold counts despite the large relative bulk contrast. This excludes the single G240 chart as the sole source of the contrast, not continuum uncertainty or sensitivity to the physical choice of seed. This G360 comparison does not also change the mother closure.

Run `python -W error kinetics/one_to_two_both_massive_moment_matched_g360.py wide 16000 scratch-checkpoints` (or `alternate`). Reduce the four retained orbits with `python -W error kinetics/one_to_two_both_massive_moment_matched_g360_receipt.py kinetics/results/both-massive-moment-matched-g360-2026-11-29 kinetics/results/one-to-two-both-massive-moment-matched-2026-11-29.json`.
