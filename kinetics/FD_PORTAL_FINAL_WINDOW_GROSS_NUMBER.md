# Resolve gross pair production and inverse loss near the EOS floor

Restart from the exact [47.67 MeV direct state](FD_PORTAL_POST_TRANSITION_DIRECT.md). Within the same charged-lepton vacuum model, evolve both baths over a finite clock interval chosen so that the collision-off comparison ends at 10.7 MeV. The live endpoint is determined by its coupled solution, not by assuming this temperature. The cutoff is above the lower end of the accepted visible equation-of-state table.

The full FD forward pair probability is evaluated before subtracting the inverse weight. Both are positive. Multiplying the pair count by two and using the actual Hubble rate gives the positive and inverse dark count sources per unit log(a/a_start), normalized to the original count. Their difference is the signed collision source; integrating them separately checks the comoving number ledger. Conditional classical production envelopes are not used in place of the measured inverse rate.

The exact collision-off entropy/count chart supplies a second calculation of the integrated gross currents, evaluated on states that receive no feedback. The extensive-coordinate control independently inverts the live visible energy and dark number and dark kinetic-plus-scalar energy. Subtracting the dark rest mass before inversion resolves the colder states where the previous total-dark-energy inverse was not numerically robust. The physical energy and collision model are unchanged. The quoted finite-window totals must survive the two phase-space orders, two time-domain discretizations, passive quadrature refinement, and pressure-work and entropy ledgers.

## Finite result

From 47.67 to 10.6999 MeV, gross production is 6.45660e-4 and gross inverse loss is 1.12967e-5 of the original count. Their difference agrees with the evolved net increment 6.34364e-4, or 0.05496% of the count carried into this interval. Inverse loss is 1.75% of integrated gross production; its instantaneous share at the last output is 6.63%. Omitting inverse reactions therefore changes the accumulated gross balance even when the net drift is small. The terminal net source is 1.4184e-5 of the original count per unit log(a/a_start).

The collision-off chart predicts 6.34409e-4 net from the two gross components, overestimating the live value by about 0.0072%. It does not itself change the chart's count. The late threshold affinity is positive in 18 of 129 saved states, though measured summed heat is still directed into dark at all reported outputs. Therefore the sufficient all-events affinity sign is not a necessary aggregate sign test. A separate comparison uses [gross FD bounds](FD_PORTAL_GROSS_FD_SANDWICH.md) over boxes of half-width 0.008 in the log temperatures and 0.03 in η around each saved state. Their respective lower net margins are at least 0.0886 and 0.1194 in the monotone forward MB number and energy scales. The box result does not enclose the complete continuous path. BDF and Radau differ by no more than 2.65e-8 among the saved coordinates; the independent extensive solve agrees to 9.30e-11. Summing the separate forward and inverse integrals closes the count ledger to the stored quadrature tolerance.

## Reproduction

Use the exact normalized authors' EOS and posted restart:
 
```sh
cd kinetics
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
prior=results/fd-portal-post-transition-direct-2026-11-29.json
python -W error fd_portal_final_window_gross_number.py eos-range.dat "$prior" > /tmp/last-direct.json
python -W error fd_portal_final_window_extensive.py integrate eos-range.dat "$prior" > /tmp/last-extensive.json
python -W error fd_portal_final_window_passive_gross.py eos-range.dat "$prior" > /tmp/last-passive.json
python -W error fd_portal_final_window_extensive.py compare /tmp/last-direct.json /tmp/last-extensive.json \
 --passive /tmp/last-passive.json
```

No model is supplied below the validated EOS range. This is not a time-continuous heat-sign certificate, an 86 eV relic calculation, or an extrapolation to later physical epochs.
