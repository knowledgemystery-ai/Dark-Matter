# Receiving-shell refinement changes the measured initial stimulated peak

Keep the same continuous `ξ=.99` reference, mother cut and fixed-bath state. Use the same independent q-first two-point subdivision rule for all six receiving charts. Its panels follow each chart's receiving knots, so the exact integration nodes change when the receiving chart changes. Compare independently to the continuous positive spontaneous source and evaluate a uniform scalar perturbation at the frozen initial fermion seed. This is a static, directional measurement, not a full Jacobian or an evolved distribution.

| Receiving shells | Peak height relative error versus continuous initial reference | Position relative difference |
| ---: | ---: | ---: |
| 100 | −34.59% | +12.33% |
| 150 | −15.86% | +9.17% |
| 180 | −10.96% | −0.47% |
| 240 | −6.11% | +0.48% |
| 360 | −2.72% | +1.47% |
| 480 | −1.56% | −1.16% |

The static peak gets higher but its selected shell position moves nonmonotonically. The check on the positive source below q=.001 keeps the prospective 3 × 10⁻⁵ relative screen: 100 shells miss it (about −4.68 × 10⁻⁵); the other five pass. On 480 shells this separate error is ~−9.20 × 10⁻⁸ while the discrete peak height is still 1.56% low. That separates a small net quadrature error in one positive startup moment from the resolution of a localized slope. Pair number, event energy, equilibrium, empty/full boundaries and the independent directional derivative were checked on each grid. Do not infer a time-dependent early/late burst, abundance convergence, or a physical spectrum from these results.

The existing 180-shell default fixture remains unchanged byte-for-byte. Canonical comparison SHA-256 `e754a925a31caa4323fe4128f44a93b7b0e41aca38ecb59dfe808148dc009c8c`.

From `kinetics/`:

    d=2026-11-28
    python -W error one_to_two_q_first_geometry_fixture.py 2 |
      cmp - "results/q-first-geometry-g2-order2-$d.json"
    python -W error one_to_two_q_first_shell_probe.py |
      cmp - "results/one-to-two-q-first-shell-probe-$d.json"
    python -W error -m unittest test_one_to_two_q_first_shell_probe
