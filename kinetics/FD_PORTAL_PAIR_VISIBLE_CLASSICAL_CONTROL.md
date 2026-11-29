# Visible quantum statistics in the retained pair channel

In the pair channel only, replace
`f_-(E_a) f_+(E_b)` and
`[1-f_-(E_a)] [1-f_+(E_b)]`
with `exp[-(E_a+E_b)/T]` and 1, respectively. Charge symmetry
and zero visible chemical potential are those of the reference
chart. Because the daughter energies sum to the parent energy,
this keeps the exact forward/inverse ratio. The classical
visible weight has zero P₂ moment, so compare both against the
full FD kernel and against the intermediate FD kernel with only
the spin P₂ term removed. The exact elastic channel, dark Pauli
factors, propagator, expansion and retained support are unchanged.

For the 512 and 1024 radial meshes, the classical pair leg moves
the original live number, kinetic energy, and smooth q>32 kinetic
increments by **+8.27086%, +5.00846%, and +1.94359%**, respectively,
relative to exact FD. The warm shift consists of +0.12029% from
removing the P₂ term and +1.82329% from changing the angle-averaged
visible statistics at fixed flat angular kernel (common exact
denominator). The warm live-minus-frozen correction, which is
negative, grows in magnitude by about 2.70%, not 1.94 percentage
points of the whole signal. The 9.8 MeV continuation gives similar
contrasts. Relative energy balance checks stay below 2.126e−5 of
the exchanged heat and the projected number residual below 8e−14.

The approximation is quantified only for the visible pair leg of
this pinned late 20 MeV fermion chart with a free scalar spectator.
It is not a calculation with classical elastic scattering or
classical dark statistics, nor a relic-density or continuum claim.

~~~sh
export PYTHONPATH=kinetics OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python -W error -m unittest -v test_fd_portal_pair_visible_classical test_fd_portal_pair_spin_l2
for n in 512 1024; do
  python -W error kinetics/fd_portal_finite_nonthermal_bath.py "$EOS_FILE" \
    kinetics/results/fd-portal-post-transition-direct-2026-11-29.json \
    --n "$n" --segments 32 --fine --rate-one --stop-temperature .0098 --extra-panels 12 \
    --export-profile --pair-visible-classical
done
p=kinetics/results
set --
for n in 512 1024; do
  set -- "$@" "$p/fd-portal-nonthermal-endpoint-profile-$n-32-2026-11-29.json.gz" \
    "$p/fd-portal-pair-spin-l2-removed-$n-2026-11-29.json.gz" \
    "$p/fd-portal-pair-visible-classical-$n-2026-11-29.json.gz"
done
python -W error kinetics/fd_portal_pair_visible_classical_comparison.py "$@"
~~~

[Comparison and exact input hashes](results/fd-portal-pair-visible-classical-comparison-2026-11-29.json).
