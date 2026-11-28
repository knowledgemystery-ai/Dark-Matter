# Geometry-based work sharding for a future third-chart check

The earlier third-chart arithmetic probes show exact local agreement;
a paired third transfer calculation has **not** been launched by this
plan. On each of 336 frozen coarse-archive panel midpoints, reconstruct
the angular support and count all valid cosine slots plus the charged
radial Gauss slots belonging to occupied histogram support. The count
uses the common outer 8-by-8 cosine/radial geometry. It does not evaluate
a spin sum, a new transport coefficient, or a partial integral.

With four consecutive groups of 84 panels the proxy totals are
241,386,416; 212,845,984; 146,315,136; and 56,730,744. Assigning each
panel, in decreasing proxy order, to the currently lightest group
yields four 84-panel groups with respective totals 164,332,728;
164,306,024; 164,315,656; and 164,323,872. The maximum proxy falls by
about 31.9%, and the max/min ratio drops from 4.255 to less than 1.001.
Both layouts have exactly the same 336-panel membership and total proxy
657,278,280. This is a scheduling estimate, not a measured wall-time
reduction; a future run must check actual costs and still pass all
scientific gates.

The four exact plans only inform a later third-chart candidate after
the fine candidate and the original independent checks are assessed.
Do not treat the complete coarse geometry as a paired third result.

Replay from kinetics/:

    export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
    python -W error finite_mass_qed_native_third_transfer_geometry_workplan.py results/third-transfer-bridge-0.jsonl.gz 4
    python -W error -m unittest test_finite_mass_qed_native_third_transfer_geometry_workplan

The gzip artifact stores all exact ordered geometry counts and the work
groups. The program's output must match its decompressed bytes.
