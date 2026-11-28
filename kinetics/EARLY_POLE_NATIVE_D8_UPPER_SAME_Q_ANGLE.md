# Higher angular orders preserve both held number signs at identical q

Recompute just the two original fine abscissas bracketing the
archived sampled sign reversal inside panel 176 of bin 26. Hold
q, positive scalar donor, scalar mass, pole, residue, chart and
reflection fixed. Change angular orders from (10,16,24) to
(14,22,36); do not change the radial support or start a new band.

| Exact archived q (shown in decimal) | Original/refined neutral number occupation | Observed common sign |
|---:|---:|---:|
| 1.2228939785131198e-5 | 2.584557438255905e-9 / 2.584557438255893e-9 | gain |
| 1.2256539426087134e-5 | 2.586578943666078e-9 / 2.586578943666049e-9 | loss |

The maximum relative change of any gross angular coefficient is
less than 1.10e-13. Exact independent extremes of the two
affine/inverse sets retain opposite signs with the original
common held number occupation (2.586253803697513e-9). Raw angular
nodes are preserved verbatim and the result replays exactly. This
is a fixed-q angular check at these two samples only, not a bound
on the continuous angular integral, a location of a continuum
zero, or a sign across any unsampled interval.

From kinetics/:

    export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
    d=2026-11-28; p=$(mktemp -d)
    cp "results/d8-upper-same-q-angle-nodes-$d/"*.json "$p/"
    python -W error early_pole_native_d8_upper_same_q_angle.py results \
      "results/early-pole-native-d8-upper-signed-nodes-$d.json" \
      "results/early-pole-native-d8-upper-neutral-threshold-$d.json" "$p" finish |
      cmp - "results/early-pole-native-d8-upper-same-q-angle-$d.json"
    python -W error -m unittest test_early_pole_native_d8_upper_same_q_angle
