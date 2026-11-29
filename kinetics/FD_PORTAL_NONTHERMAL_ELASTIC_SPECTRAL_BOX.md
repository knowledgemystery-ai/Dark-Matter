# Hold one smooth warm diagnostic and test the others

Keep the same prescribed reciprocal ±1% elastic-rate box and the
integrated local-heat, endpoint kinetic, and endpoint pressure
constraints. On the exact frozen event measure integrate five smooth
kinetic readouts with q thresholds 16, 24, 32, 40 and 48. All thresholds
use the already established log width 0.18. They are weighted kinetic
moments, not hard tail fractions.

The q32-maximizing witness shifts the other four readouts by
+0.68275%, +0.79377%, +0.82189%, and +0.82364% at 32 panels.
When adding q32 itself as a fourth exact constraint, independently
maximized shifts at q16, q24, q40 and q48 are 0.32033%, 0.08740%,
0.02559%, and 0.03366%. These are four different witnesses, not a
simultaneously attainable vector. The selected q32 control cannot
by itself bound all diagnostic shapes in this declared box.

Exact q32 and prior integrated rates replay, the matched
16 and 32 panel checks agree, and all archived witness
constraints are re-evaluated independently. This is not a
physical error bar, live state, or transfer-function result.

~~~sh
export PYTHONPATH=kinetics OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python -W error -m unittest -v test_fd_portal_nonthermal_elastic_spectral_box
python -W error kinetics/fd_portal_elastic_spectral_box.py "$EOS_FILE" \
  kinetics/results/fd-portal-post-transition-direct-2026-11-29.json --segments 32
~~~
[Frozen per-bin tape and separately attainable witnesses](results/fd-portal-nonthermal-elastic-spectral-box-2026-11-29.json.gz).
