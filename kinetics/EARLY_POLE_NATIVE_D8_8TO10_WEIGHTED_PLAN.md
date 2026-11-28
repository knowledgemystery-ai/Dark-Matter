# Exact next weighted D8 aperture q=[8,10] × 10⁻⁶

The already admitted middle ends at q=8 × 10⁻⁶; this plan uses the
other side of that exact cut and stops at the actual stock q=10 × 10⁻⁶
edge. It shares no panel interiors with the middle or with the
separate selected upper aperture. The remaining interval between
10 × 10⁻⁶ and the beginning of the previous upper comparison is
not included. The older D2 and D4 exact held number boxes on this
span are both negative; this plan supplies no D8 sign or rate.

The 30 original hosts 119–148 give clipped IDs 120–149. The
coarse stock-vs-reflected arithmetic canary is original panel
133, bounds [8.916850172118,9.035754010721089] × 10⁻⁶.
All nine coefficients agreed within 1.111 × 10⁻¹⁵ relative.
Keep the archived original stock line and all four reflected
records. The identical clipped interior panel 134 may seed
only the coarse run; the fine run has no seed. The two
separate weighted full runs are defined but are not admitted by
this one-panel method check. Keep the 6 × 10⁻⁵ all-per-panel
paired gate unchanged.

From kinetics/:

    export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
    d=2026-11-28
    source=$(mktemp -d)
    cp "results/d8-8to10-coarse-canary-checkpoints-$d/"* "$source/"
    python -W error early_pole_native_d8_8to10_plan.py results | cmp - "results/early-pole-native-d8-8to10-plan-$d.json"
    python -W error early_pole_native_d8_8to10_coarse_canary.py results "$source" | cmp - "results/early-pole-native-d8-8to10-coarse-canary-$d.json"
    python -W error -m unittest test_early_pole_native_d8_8to10_plan

For a new independent full run, execute
early_pole_native_d8_8to10_weighted_run.py with arguments results,
a new scratch directory, and mesh1 or mesh2 in separate workers.
Only after both scopes complete use finish, with the same scratch.
