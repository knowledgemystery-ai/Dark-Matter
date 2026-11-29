# First-order pair and elastic corrections to a freely redshifted spectrum

Start from the exact 47.67 MeV state. Keep the visible temperature and Hubble rate on the prescribed common-bath collision-off chart, but use the actual freely redshifted fermion occupation in every dark phase-space factor. Integrate each collision source only once along that background. There is no feedback on the bath trajectories or feeding of the accumulated perturbation back into the collision kernel.

Project the one-body number and energy increments with nonnegative smooth weights in q=p exp(x−x_start)/T_dark,start. The thresholds are 1, 2, 4, 8, 16 and 32 in these units, with overlapping transitions in log q. They are not sharp bins. Number and local energy sum exactly to the independent inclusive timelike kernel. For an elastic event the dark particle moves from one momentum to another, so the number increment is identically zero after summing bands. Redshift the acquired or removed kinetic energy from its event time to the 10.7 MeV endpoint separately from recording the local energy transfer.

## Finite result

- Pair production and inverse removal are 6.45548e-4 and 1.10662e-5 of the original count. Elastic activity is 3.15776e-4 events per original count, but adds zero total dark count. Its redistribution makes the lowest smooth momentum band's net number increment slightly negative (−9.52e-7 of the original count) even with overall growth.
- The signed total number increment is 0.05498% of the count carried into the interval. The redshifted endpoint kinetic energy grows by 0.1922% relative to the freely redshifted value. In the smooth window above q=8 the corresponding kinetic increase is 0.8837%. These weighted percentages use the actual collisionless background in each window, not the common-temperature FD replacement.
- An upper bound on the absolute signed number-measure perturbation is the gross pair additions plus removals plus twice the elastic event count, or about 0.1116% of the carried count. The bound is on this first-order correction, not on an exact nonlinear distribution or on unbounded energy moments. Two independent panel and phase-space rules reproduce the reported band increments.

This diagnostic does not replace the [live thermal calculation](FD_PORTAL_FINAL_WINDOW_GROSS_NUMBER.md). The collisionless background and first-order source probe the shape assumption and the sign of redistributions in a restricted charged-lepton vacuum portal. They do not establish a dark-sector thermalization mechanism or a relic abundance.

```sh
cd kinetics
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
prior=results/fd-portal-post-transition-direct-2026-11-29.json
python -W error fd_portal_redshift_first_order_pair_source.py eos-range.dat "$prior" > /tmp/source-pair.json
python -W error fd_portal_redshift_first_order_elastic_source.py eos-range.dat "$prior" > /tmp/source-elastic.json
python -W error fd_portal_redshift_first_order_spectrum.py /tmp/source-pair.json /tmp/source-elastic.json
```
