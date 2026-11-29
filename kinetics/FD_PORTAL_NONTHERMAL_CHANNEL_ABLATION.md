# Separate channel attribution from independently evolving counterfactuals

Use the same fixed 512-radial, 32-panel charged-lepton vacuum test and
identical initial distribution, EOS, Friedmann treatment, and free
scalar. Evolve pair-only and elastic-only controls separately, each with
its own visible entropy and Pauli feedback. For each control subtract
its own frozen increment; divide all feedback differences by the
absolute combined feedback difference. The pair and elastic frozen
increments sum to the combined result within 4e-14.

At rate one, the separately evolved pair-only and elastic-only warm
suppressions account for 37.86% and 3.54% of the combined warm
suppression, respectively. The remaining 58.60% is the mixed difference
`delta_both - delta_pair - delta_elastic`, not a third scattering
process. The analogous mixed fractions are 38.20% for endpoint kinetic
energy and 6.00% for total number. The
[shared-trajectory flavor budget](FD_PORTAL_NONTHERMAL_FLAVOR_BUDGET.md)
instead places 59.31% of the warm suppression in elastic events with
both kernels present. A small isolated elastic effect is therefore not
evidence that removing elastic scattering has a small effect.

Elastic number is analytically unchanged. Report a null relative
elastic number coefficient, not a ratio of two rounding residuals;
the absolute elastic number discrepancy is at most 1.04e-25 in the
internal comoving measure, versus a combined number increment of
about 5.31e-9. Both ablations retain the independent pressure-work
audit with each residual below 3e-5 of its respective transferred
heat. These controls do not establish a relic abundance or an
evolving scalar-sector result.

~~~sh
export PYTHONPATH=kinetics OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python -W error -m unittest -v test_fd_portal_nonthermal_ablation
for channels in both pair elastic; do
  python -W error kinetics/fd_portal_finite_nonthermal_bath.py "$EOS_FILE" \
    kinetics/results/fd-portal-post-transition-direct-2026-11-29.json \
    --n 512 --segments 32 --fine --rate-one --channels "$channels"
done
~~~
[Counterfactual and additive-control ledgers](results/fd-portal-nonthermal-channel-ablation-2026-11-29.json).
