# Native third candidate: paired experiment admitted, not completed

The actual [complete fine N34 pair](INDEPENDENT-NATIVE-FINE-THREE-AZIMUTH-COMPLETE-2026-11-28.md)
now passes, including its separate charged sign contributions.
The independent admission command replays that exact receipt from
both preserved fine archives before planning the separate third
experiment. It uses the original exact 336-row third support and the
four verified third point controls (3, 329, 222, 223). No fine
row or original third coarse coefficient is reused as a new result.

Four original geometry-balanced shards have 84 panels each.
Both third meshes use the same pole, aperture [0.0015,0.004],
and effective azimuth order 34. The two radial/angle rules are
(4,8,8) and (6,12,12); the archived fixed sign split is 223/113.
The previously frozen worker runs no more than eight assigned
panels at once and independently accumulates stable charged energy
on each panel. It does not modify the stock fine or third past jobs.

The complete packing and comparison tools are readied and tested
on synthetic positive and rejected fixtures. For admission of
a real result, require *both* 336-panel exact ledgers with matching
provenance. Independently reclose each panel's scalar and centered
energy, affine structure, and charged energy. The original 3e-5
limit applies separately to the paired observed total number/
energy, charged total, and both signed charged groups. Retain an
explicit rejection if any limit fails. A completed launch, run
prefix, or real-past archive is not numerical evidence of this
new aperture. No third join or physical claim is made here.

From kinetics/, with earlier exact reference files and the two
reassembled fine tar archives:

    export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
    d=2026-11-28
    python -W error finite_mass_qed_native_third_candidate_admission.py \
      "$root" "$fine_controls" "$fine_receipt" "$fine_tar_1" "$fine_tar_2" |
      cmp - "results/native-third-candidate-actual-admission-$d.json"
    python -W error -m unittest test_finite_mass_qed_native_third_candidate_complete

The worker takes those same five inputs, plus its scratch directory,
mesh order, shard ID and start (inclusive), stop (exclusive) index in
the immutable shard roster. Use a separate directory for each future
admitted ledger pair. After actual complete workers, the complete
tool supports pack(source, destination, order) and compare with
the same five prerequisite files and the two third archive paths.
