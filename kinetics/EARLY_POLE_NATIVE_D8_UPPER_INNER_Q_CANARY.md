# Two new upper D8 abscissas tighten the observed numerical sign bracket

Freeze two new q inputs strictly within the previously checked
fine-node bracket of panel 176, in the same scalar bin 26. The
pair lies symmetrically around the secant's predicted crossing,
at a predeclared distance of one sixteenth of the previous bracket
width per side. Use this only to propose new abscissas: the
linear estimate supplies no sign evidence.

Actually evaluate angular orders (10,16,24) and (14,22,36)
separately at both new q values, at the same held state and fixed
pole as before. These are four new angular evaluations, not
interpolated or reused angular terms.

| New fixed q | Observed held number sign | Max relative angular component difference |
|---:|---:|---:|
| 1.2250375308099206e-5 | gain | 1.855e-13 |
| 1.2253825263218698e-5 | loss | 8.803e-14 |

The previous component gate is unchanged, and exact independent
coefficient extremes from the two orders retain the opposite
signs. The observed sign bracket is eight times narrower, down
to 3.44995512e-9 in q. Both raw original byte records are preserved.
The verifier reconstructs the signs and threshold from their
numbers and independently checks each canonical record digest.

This is evidence about the signs at two specific tested q values,
not a proof of continuity, a unique physical root, a bound on
angular continuum error, or a result for another chart.

From kinetics/:

    d=2026-11-28
    python -W error early_pole_native_d8_upper_inner_q_receipt.py \
      "results/early-pole-native-d8-upper-inner-q-canary-plan-$d.json" \
      "results/d8-upper-inner-q-canary-nodes-$d/" |
      cmp - "results/early-pole-native-d8-upper-inner-q-canary-$d.json"
    python -W error -m unittest test_early_pole_native_d8_upper_inner_q_receipt

The canary command takes the original result directory, original
signed-node receipt, neutral-threshold receipt, earlier same-q
paired receipt, its raw-node directory, and scratch directory,
followed by plan, left or right. The byte-preserving node replay
does not recalculate already completed records.
