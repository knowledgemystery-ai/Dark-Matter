# Two-mesh number and energy balance does not restore the sampled switch count

Use the previously archived common ±0.1% smooth profile that
added two sampled gain/loss switches. Retain its original reversal
support. Add compact nonoverlapping C¹ smoothstep bumps at
separate places inside original upper panels, outside the reversal.
This time balance five distinct constraints together:

1. The exact geometric integral of q² δn(q).
2. Number and centered scalar energy in the first fixed numerical mesh.
3. Number and centered scalar energy in the second fixed numerical mesh.

The four sampled rows use exact binary radial weights and abscissas
and the represented stable centered energy q²/(hypot(q,m)+m)
at the fixed archived scalar mass. Number plus centered energy also
preserves the represented scalar-energy sum, defined by adding the
same mass times number. No transfer rate, angular factor, physical
distribution or continuous energy function is re-integrated.

Use a normalized candidate search for bump coefficients, then solve
a five-row correction in exact rational arithmetic. The certificate
contains each signed rational coefficient as a hex numerator and
denominator and checks all five rows separately in the original units.
The largest new bump is only 3.462e-6 of the nominal occupation.
The supports are disjoint, hence the maximum relative amplitude
remains 0.1%. The two verified original meshes still give exactly
three sampled switches, while each total loss changes by less
than two parts per million. This is an example under the prescribed
geometric and sample measures, not a statement about evolution,
continuum energy conservation, or the number of physical zeros.

![Original and balanced signed gain/loss factors at sampled q nodes](results/d8-upper-five-balance-zoom-2026-11-28.svg)

From kinetics/ with the prior exact upper archives:

    export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
    d=2026-11-28; p=$(mktemp)
    python -W error early_pole_native_d8_upper_five_balance.py results \
      "results/early-pole-native-d8-upper-signed-nodes-$d.json" \
      "results/early-pole-native-d8-upper-balanced-smooth-switch-$d.json" > "$p"
    gzip -dc "results/early-pole-native-d8-upper-five-balance-$d.json.gz" | cmp - "$p"
    python -W error -m unittest test_early_pole_native_d8_upper_five_balance
    python -W error early_pole_native_d8_upper_five_balance_figure.py results \
      "results/early-pole-native-d8-upper-signed-nodes-$d.json" \
      "results/early-pole-native-d8-upper-five-balance-$d.json.gz" \
      "results/d8-upper-five-balance-zoom-$d.svg"
