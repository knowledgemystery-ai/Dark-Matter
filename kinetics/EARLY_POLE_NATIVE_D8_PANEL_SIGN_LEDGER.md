# An upper D8 integrated loss hides a lower-q gain

At the same common held finite occupation, replay exactly both
mesh ledgers on all three already accepted apertures. Form each
panel's signed bound with exact rational arithmetic, using the
minimum and maximum of both mesh coefficients independently.
Then sum signed bounds only to complete native panel edges. No
new panel integration or interpolated q is used.

Central and middle panels agree individually with their aggregate
signs: losses for D2, gains for D4 and D8. All upper D2 and D4
panels are losses. Upper D8 is different. All three moments gain
on the first 20 complete panels and lose on the following 18.
The common edge is q=1.2317969781819176e-5, inside scalar bin 26,
not a scalar-bin discontinuity. The total remains a loss. The
ratio of summed absolute panel net contributions to absolute total
number net is about 1.3940; the positive first block is not negligible.
Number and full scalar-energy cumulative prefixes first become
negative at q=1.3592223282582193e-5; centered energy crosses one
native edge earlier, at 1.3269369822998557e-5.
The adjacent pair keeps its opposite signs across all three moments
for constant held occupation strictly between about 2.58565970e-9
and 2.60323096e-9. This local window is appreciably tighter than
the earlier tolerance for the three integrated aperture signs.

An independent calculation from the signed angular terms at all
original upper D8 abscissas reproduces the final number net to
relative discrepancy below 4.3e-15 on both meshes. It also refutes
reading the positive integrated panel as uniformly positive at
its sampled abscissas. Both meshes give one sampled positive to
negative number transition **within** the last positive integrated
panel (176), in scalar bin 26.

| Mesh | Last sampled positive q | First sampled negative q |
|---|---:|---:|
| Coarse | 1.22171627718e-5 | 1.22683164394e-5 |
| Fine | 1.22289397851e-5 | 1.22565394261e-5 |

The reported panel and sampled signs are numerical statements for
held inputs. The grouped panel signs do not prove pointwise signs,
continuity, a unique physical root, or a spectral statement for an
unmeasured q gap.

From kinetics/ with the complete original numbered receipts:

    export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
    d=2026-11-28; p=$(mktemp -d)
    for i in 1 2; do
      python -W error early_pole_native_d8_middle_checkpoint_pack.py unpack \
        "results/fine-d8-middle-weighted-node-ledger-mesh$i-$d.jsonl.gz" "$p/mesh$i" "$i"
    done
    gzip -dc "results/early-pole-native-d8-middle-weighted-only-$d.json.gz" > "$p/core.json"
    python -W error early_pole_native_d8_panel_sign_ledger.py results results "$p" "$p/core.json" \
      "results/early-pole-native-d8-affine-profile-region-$d.json" > "$p/result.json"
    gzip -dc "results/early-pole-native-d8-panel-sign-ledger-$d.json.gz" | cmp - "$p/result.json"
    python -W error early_pole_native_d8_upper_signed_nodes.py results |
      cmp - "results/early-pole-native-d8-upper-signed-nodes-$d.json"
    python -W error -m unittest test_early_pole_native_d8_panel_sign_ledger
