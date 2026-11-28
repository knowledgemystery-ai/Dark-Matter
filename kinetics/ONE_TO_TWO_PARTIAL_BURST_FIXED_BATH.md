# Thermal daughter prepopulation in the fixed-bath burst benchmark

[Wen Yin, arXiv:2608.26709v1, Appendix A.2, Eqs. (42)–(44)](https://arxiv.org/html/2608.26709v1#A1.SS2) estimates a late partial burst by scaling its empty-daughter abundance with 1−ξ³ and explicitly leaves a kinetic check for future work. This is a separate, limited test of the idea using the project's [existing fixed-bath operator](one_to_two_fixed_bath.py), not a reproduction of the paper's cosmology or a change to the finite QED pole. The mother stays thermal at fixed T, M/T=0.1, both daughter species are massless, and the boson starts empty. Only the fermion daughter is prepopulated, with a massless Fermi–Dirac occupation at T′/T=ξ, conservatively averaged over the actual receiving shells. Its initial number agrees with the independent analytic ξ³ scaling; the time-dependent conserved quantity is boson number minus the *increment* in daughter fermion number.

The table shows the generated boson number relative to the matched empty-daughter run, at tΓ=0.03. The range spans all three original radial, angular and daughter-grid configurations. The last model column is a late parametric reference, not a finite-time target to which the solver was fit.

| ξ | Observed generated ratio at tΓ=0.03 | 1−ξ³ |
| ---: | ---: | ---: |
| 0.80 | 0.4833–0.4894 | 0.4880 |
| 0.95 | 0.1469–0.1538 | 0.1426 |
| 0.99 | 0.00107–0.03427 | 0.02970 |
| 1.00 | 0.000919–0.000928 | 0 |

For ξ=0.99 the coarse run has only ~19% of its generated number at q<0.1 at this age; the two finer grids give ~97%. At tΓ=0.06, the three number ratios are still spread over 0.0318–0.0458. Tightening the finest BDF time step and tolerances moves the ξ=0.99 generated number by at most 2.1 × 10⁻⁶ relative at the reported ages, not enough to explain momentum-grid dependence. At ξ=1 finite ordinary production survives from the empty boson state; this is not a same-temperature equilibrium of *all* species. The no-stimulation branch is a diagnostic that retains inverse reaction, not a second physical model. None of these finite-time runs certifies saturation, momentum-shape convergence or a cosmological abundance.

## Independent negative energy control

The original on-shell event identity and geometrical bin interpolation checks still pass. However, **evaluating different statistical gain–loss values in the four receiving-bin pairs changes the weights**. The geometrical identities alone do not enforce exact conservation of the *actual* discrete daughter energy source. Independently compare the deposited rate from the RHS with the same rates times the actual parent event energies, and reconstruct their difference directly using each pair's energy offset. The three routes close the discrepancy to about 7 × 10⁻¹⁶ relative to the gross event energy scale. On the finest tested grid at tΓ=0.06, the discrepancy is +3.80% of that gross scale with initially empty daughters, +3.69% at ξ=0.99, and +0.197% at ξ=1, in stimulated runs. This is an instantaneous energy-source mismatch, not a fraction of energy accumulated during the trajectory and not a violation of the paired *number* check. The fixed mother bath itself is externally maintained; no whole-system physical energy evolution is inferred.

## Reproduction

All original 15 grid/seed pairs and three tighter finite-time controls are retained, including terminal occupations and the two branches. Their uncompressed hashes are in the receipt. Invoking the summary on raw and packed inputs gives identical bytes and independently replays the original zero-seed run at tΓ=0.03 on all three grids.

    export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
    d=2026-11-28
    python -W error one_to_two_partial_burst_receipt.py \
      "results/fixed-bath-partial-burst-traces-$d" --packed |
      cmp - <(gzip -dc "results/one-to-two-partial-burst-fixed-bath-$d.json.gz")
    python -W error one_to_two_partial_burst_control.py 2 3
    python -W error one_to_two_partial_burst_control.py 2 3 --tight
    python -W error -m unittest test_one_to_two_partial_burst_control
