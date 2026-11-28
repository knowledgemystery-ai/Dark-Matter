# Native fine transfer bridge: complete meshes, failed numerical gate

At the same frozen T pole and (k=0.0015), the coarse and medium
quadratures cover the identical 234-panel scalar interval
(0.0015 le q le 0.004). Both panel archives are complete, and each
passes the original topology and per-panel ledger closure checks. **The
bridge is not admitted:** with the unchanged relative-drift gate
(3	imes 10^{-5}), the three number/scalar/centered moments have worst
drift (6.47648	imes 10^{-4}), and charged-energy transfer has worst
drift (1.24825	imes 10^{-3}) (41.6 times the gate). The inverse column
is worst in both comparisons.

The transfer cut is at (q=0.0021328021466529346); 154 panels precede
it and 80 follow it. Splitting charged-energy transfers before taking their
sum does not resolve the discrepancy: maximum within-sign drift is
(4.14787	imes 10^{-5}) before and (9.46575	imes 10^{-4}) after.
The ten largest panel differences account for 76.35% of the absolute
variation in the charged inverse column. They are all beyond the crossing
and in panels 216–233 (zero-based); these are diagnostic priorities, not
an error bound on the other panels.

The two exact gzip archives and hashes allow independent replay of the
**rejection**, not a rate, sign of the physical net, or statement about
the third archive. The attempted remedy is a separate full 234-panel
((6,12,12,24)) run on the unchanged cuts, to be compared to the medium
mesh with the same aggregate gate and a separate sign check. No hybrid
partial-domain result substitutes for that comparison.

From `kinetics/`, run:

```sh
python -W error finite_mass_qed_native_transfer_rejection.py \
  --root results \
  --cold results/finite-mass-qed-fixed-pole-cold-scalar-band-2026-11-28.json \
  | cmp - results/finite-mass-qed-native-fine-transfer-rejection-2026-11-28.json
python -W error -m unittest test_finite_mass_qed_native_transfer_rejection
```

The original `finite_mass_qed_native_scalar_bridge_receipt.py transfer-bridge
--grids fine` must exit nonzero on these archives with
`ArithmeticError: ('Unresolved bridge', 'fine', ...)`. This expected
rejection is deliberately not written to the admitted bridge joins.
