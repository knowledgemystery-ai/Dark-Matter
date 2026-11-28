# Guarded stock control and exact replay for the last upper D8 gap

A future calculation on the eight frozen D8 panels uses two
original local meshes. Before an independent arithmetic canary
can compute, the original 8–10 acceptance reducer must reproduce
both preceding aperture archives. The only canary is original
panel 152, on coarse mesh. Its reflected real-Pauli and stock
weighted coefficient arrays must agree within 2e-12, independently
binding plan, fixed pole, state, exact native topology, and sources.

Both full workers first reproduce the canary without calculating
new nodes there. Only identical coarse nodes from panel 152 can
seed their own corresponding panel; no fine input is seeded.
Two separate ledgers use the same declared nodes and guard their
own working files. No result is admitted until all 32 and 64
canonical node records are available and their original byte
sequences survive compression and restoration. The reducer checks
positive affine and centered-energy closure. It retains the
original 6e-5 paired discrepancy threshold for each weighted
and raw panel component and each aggregate. A wider independent
joined aperture and any older-chart comparison are separate.

The geometry dry run and synthesized admission/rejection tests
are not numerical evidence for the final gap. No workers or
canary were started; the preceding 8–10 acceptance is pending.

From kinetics/, set root to results/, prior to the restored accepted
8–10 node directory, and p8 to its accepted exact receipt:

    python -W error -m unittest test_early_pole_native_d8_last_upper_gap_weighted
    python -W error early_pole_native_d8_last_upper_gap_canary.py \
      "$root" "$canary" "$prior" "$p8" --allow-compute > "$canary_receipt"
    python -W error early_pole_native_d8_last_upper_gap_weighted.py \
      "$root" "$gap" "$prior" "$p8" "$canary" "$canary_receipt" mesh1
    python -W error early_pole_native_d8_last_upper_gap_weighted.py \
      "$root" "$gap" "$prior" "$p8" "$canary" "$canary_receipt" mesh2
    # Pack and restore each exact mesh with the separate package utility;
    # repeat finish on both the originals and the restored nodes.
    python -W error early_pole_native_d8_last_upper_gap_weighted.py \
      "$root" "$gap" "$prior" "$p8" "$canary" "$canary_receipt" finish
