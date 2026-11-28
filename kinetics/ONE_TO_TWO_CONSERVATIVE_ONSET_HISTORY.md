# The two finite trajectories cross the same sampled cold windows

Restart the q/E2 and split-240 calculations from their exact 8000-step vectors at tΓ=.01. Advance another 8000 autonomous capacity-limited steps with the same timestep, recording every 100 accepted steps. Both terminal vectors match the uninterrupted 16,000-step [.02 calculation](ONE_TO_TWO_TWO_GEOMETRY_LATE.md) exactly, component by component. Independent number and integrated energy accounting passes on each restarted interval.

| Threshold using shell mean q<.1 | Last sampled below → first sampled at/above, tΓ |
| --- | --- |
| Cold share reaches 50% | .013125 → .013250 |
| Cold number / T³ reaches .001 | .015625 → .015750 |
| Cold share reaches 90% | .016250 → .016375 |

Both geometries give these same sampled brackets. The cold number rises from about 1.902 × 10⁻⁵ at .01 to about .00639 at .02, so the share rise is not merely a denominator effect. These are first **sampled** crossings on one fixed receiving chart. They do not bound unsampled variation, determine an ignition time on other spatial grids, or imply a physical or cosmological transition.

Both 81-row trajectories are retained losslessly. Raw and packed reductions agree exactly, SHA-256 `d45f1c543b3e1e5a5b6c3256b1490b0ea198d8f6c86b37190a56970b586abab1`.

From `kinetics/`:

    export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
    d=2026-11-28
    python -W error one_to_two_conservative_onset_receipt.py \
      "results/late-cold-crossings-$d" "results/q-and-angle-late-traces-$d" \
      "results/one-to-two-two-geometry-late-$d.json" --packed |
      cmp - "results/one-to-two-conservative-onset-$d.json"
    python -W error one_to_two_conservative_onset_history.py qE2 \
      "results/q-first-event-flow-$d/order2-n8000.json.gz"
    python -W error -m unittest test_one_to_two_conservative_onset_receipt
