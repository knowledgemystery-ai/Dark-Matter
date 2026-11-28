# Reproduce the separately admitted weighted D8 central chart

Keep the [predeclared stock D8 gate](EARLY_POLE_ENDPOINT_FINE_D8_CENTRAL_COLD_BAND_PROTOCOL.md) with its exact original D4 subband reference. It must accept both complete, unmodified stock ledgers on the same exact (q=[3,5]	imes10^{-6}) aperture, state, and pole. Only afterward use the separate exact-patch D2/D4 ledgers to sharpen same-aperture ratios and conditional numerical signs. The original and downstream receipts are distinct. No upper raw-band or full cold-band inference is made from this calculation.

```bash
cd kinetics
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python -W error -m unittest test_early_pole_native_d8_central_exact_chart_comparison
d=2026-11-28
python -W error early_pole_endpoint_fine_d8_central_cold_receipt.py \
  "results/early-pole-cell-endpoint-fine-d8-x05-state-$d.json.gz" \
  "results/early-pole-fine-d4-cold-subband-enclosure-$d.json" \
  "results/fine-d8-central-cold-stock-mesh1-$d.jsonl.gz" \
  "results/fine-d8-central-cold-stock-mesh2-$d.jsonl.gz" |
  cmp - "results/early-pole-native-d8-central-stock-$d.json"
python -W error early_pole_native_d8_central_exact_chart_comparison.py results \
  "results/fine-d8-central-cold-stock-mesh1-$d.jsonl.gz" \
  "results/fine-d8-central-cold-stock-mesh2-$d.jsonl.gz" |
  cmp - "results/early-pole-native-d8-central-exact-chart-comparison-$d.json"
```

## Completed weighted central result

Both unmodified stock quadratures have all 34 central panels. Their integrated moments differ by at most (6.21	imes10^{-14}) relative. At the original common held occupation (2.5862538037	imes10^{-9}), the exact-chart number net is negative on D2 ((-1.71193	imes10^{-16})), positive on D4 ((+8.68643	imes10^{-18})), and remains positive on D8 ((+3.60801	imes10^{-18})). The D8 residual is 29.22% of its own gross inverse term. Its gross forward and inverse number terms are about **20.00%** and **17.37%** of the corresponding exact D4 terms. The wider original preregistered D4 comparison remains in a separate, unchanged-source receipt.

The D2, D4 and D8 central-band number roots are approximately (2.91536,2.30469,2.00150), all in units of (10^{-9}). At its own central number root, the observed D8 centered-energy net box is about (-4.5760	imes10^{-28}); the older two charts also give negative centered net at their own roots on this aperture. This is neither constant-occupation evidence outside the central band nor a physical cooling trajectory. The observed mesh box is not a continuum integration error or spatial-convergence bound.
