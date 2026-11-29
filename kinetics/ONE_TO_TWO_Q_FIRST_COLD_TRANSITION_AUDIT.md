# Cold receiving refinement can create a false maximum at a sharp grid edge

The [fixed-node receiving test](ONE_TO_TWO_Q_FIRST_FIXED_GRID_CROSS.md) isolates a large finite receiver effect. Here recover its static mechanism with only selected changes to the initial G180 common momentum chart. Use exactly the previously checked ξ=.99 donor and the same uniform scalar ray; this is not a nonlinear trajectory, an eigenvalue, or a changed deposition rule.

Abruptly divide the 21 original cells touching q=.0004–.0021 into 2, 4 or 8 subdivisions. The response near the true continuous peak remains about 11–12% low; the eight-way chart produces an apparent global maximum at q=.002222 rather than the continuum .000864. At that false peak the physical continuum slope is only 38.05% of the real maximum. The conservative linear deposition basis integrates to **2.98 times** the receiving cell's own volume there. With the exact event donor, dividing by the integrated basis volume for *diagnostic purposes only* gives 37.18%, close to the continuous slope. This identifies a transition-projection artifact, not new dynamics. Do not renormalize the live accumulation by this factor: that would change the conserved deposition.

Taper the local log spacing continuously through q=.00022–.004. The false transition peak disappears, but cold refinement alone still leaves the true region about 11.6% low. Add a gradual refinement in the warm donor range 1.8–12 (while keeping an otherwise identical cold taper). With 42 additional warm cells, the static peak error is about −0.86%; with 84, about −0.29%. The 285-shell tapered chart has 127,054 positive adapted nodes; remapping a single common dense anchor independently gives −0.88%. This cross-check shows that both the cold receiver transition and warm-daughter reconstruction matter, even though the direct initial cold source already passed its old screen. No finite convergence or physical conclusion is implied.

From `kinetics/`:

    export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
    python -W error one_to_two_q_first_cold_refinement.py |
      cmp - results/one-to-two-q-first-cold-refinement-2026-11-29.json
    python -W error one_to_two_q_first_cold_transition_audit.py |
      cmp - results/one-to-two-q-first-cold-transition-audit-2026-11-29.json
    python -W error one_to_two_q_first_tapered_cold_receiving.py |
      cmp - results/one-to-two-q-first-tapered-cold-receiving-2026-11-29.json
    python -W error -m unittest test_one_to_two_q_first_cold_transition_audit
