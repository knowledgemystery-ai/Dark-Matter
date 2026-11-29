# DM-AUDIT-PAULI-REMAP-20261129-1644Z — Pauli extrema and conservative parent-q remap

## Scope and intention

Read current general/project instructions and source refs. Canonical audit checkpoint 0e73862ac673c4a04eb147be9b00243e7a161d00; main snapshot f77e75a43e99f03c5ae4dc1d732731bbb9ba3fca; open PR #1 pinned 90c141722376dab64e4cd10422d545474817787c (base ea6ec461997600d5f00bf244ea808607d40ef8dd); PR #2 pinned 5c75413ce8f40073cf4951ae3dec48ec89d16db7. Main CLASS work already covered by other agents; discovered FRW ledger cancellation already addressed in [#8](https://github.com/IskanderAbdullin/Dark-Matter/pull/8), not double-counted. Selected two previously unaddressed numerical finite-volume domain weaknesses, with isolated reversible corrections, no new physical-model or method claim. First-major-paper untouched.

## 1. Pauli extrema: confirmed scale-dependent premature stop (P2 numerical domain)

Original source [pauli_energy_bounds.py](https://github.com/IskanderAbdullin/Dark-Matter/blob/90c141722376dab64e4cd10422d545474817787c/kinetics/pauli_energy_bounds.py), blob 738fa6c9c56fa9519317873c168e01551c691738; original tests blob 6952819e15779fc7095b519ae858dfd722953239; imported parent remap blob d1f56bd9db5fa29061c95312e71dd20b714784d7. Local copies matched these Git hashes before execution.

For fixed N and 0 <= N_i <= C_i, sorted increasing shell energies e_i imply min/max of sum N_i e_i by filling lowest/highest cells. At full capacity N=sum C_i every cell must be full, hence the interval is a single value. Original early stop remaining <= 1e-13*max(1,N) could discard most particles. With q=[0,1e-5,2e-5,3e-5], x=1e-5, g=4:
- C=[6.754745576155854e-17,4.728321903309097e-16,1.2834016594696123e-15]; N=1.8237813055620807e-15.
- Old min=8.514189028003859e-22; max=3.536762629390117e-20.
- Full occupancy direct dot product 4.519719659449353e-20; repaired min=max=4.519719659449353e-20.

Repair only the extrema loop: stop on zero remainder, retain relative 1e-11 final remainder guard without the absolute unit floor. No alteration to quadrature, energy transfer, physical assumptions or acceptance of a physical model. [Draft upstream correction #40](https://github.com/IskanderAbdullin/Dark-Matter/pull/40), head 4150c5a2ca754c49c4a1c4bd0273944f1dad6e4d, base exact PR #1 head. Tested candidate blobs d08a8b855074f05372e7362ce543a59f2f8d56e9 and 7ccfc2e9c4f64d49170e65d03bde4e5529d940dc matched published blobs.

### Evidence
Cloud Python 3.13.5, NumPy 2.3.5, SciPy 1.17.0, pytest 9.0.2, mpmath 1.3.0.
- Existing seven tests on original: 7 passed.
- Nine added normalized LP comparisons (q scaling 1,1e-5,1e-8 and fractions .37,.9,1). Old: 6 failed, 10 passed (all six small-scale cases fail); candidate: 16 passed. Normalized both LP axes to prevent absolute solver tolerance from obscuring the manufactured counterexample.
- Ordinary default run() sorted strict JSON identical before/after (SHA256 ae0688dd446c45743463dfd3c4e7565a25dfbfe7140c5a31705bdeaab9ec585b).
- Independent arithmetic reference with 80-decimal mpmath: use analytic primitive for integral y^2 sqrt(1+y^2), P(y)=(y(2y^2+1)sqrt(1+y^2)-asinh(y))/8, dimensionless cell capacities proportional to differences of cubes, then enumerate all vertices of the fixed-number box (at most one partial cell). No original quadrature or greedy algorithm used to compute reference. All nine candidate extrema agree, maximum relative deviation 1.1102230246251565e-15. [Replay](replay_pauli_oracle.py), [measured rows](pauli_oracle.json). This is alternate arithmetic, not independent human/agent review.

## 2. Parent-q conservative overlap: confirmed false-positive domain gate (P1 numerical conservation)

Source [parent_q_remap.py](https://github.com/IskanderAbdullin/Dark-Matter/blob/90c141722376dab64e4cd10422d545474817787c/kinetics/parent_q_remap.py) blob d1f56bd9db5fa29061c95312e71dd20b714784d7 and original tests 96fe20b08729100c6d75edeb2134c42200748c09 both byte verified. The exact overlap theorem requires equal global represented endpoints. The old approximate q endpoint check and absolute number tolerance permitted silent mass loss:
- old [0,1e-14], new [2e-14,3e-14], f=[1]: old returned [0], N_before=6.754745576155851e-44 and N_after=0, 100% loss.
- old [0,1e-14], new [0,5e-15], f=[1]: old returned [1], N_after=8.443431970194814e-45, 87.5% loss.
- identical finite edges [0,1e-110] or [0,1e104] yielded NaN occupation due to underflow/overflow in q^3.
- even one-ULP mismatched endpoint accepted by original. Exact support, not closeness at unit scale, is the stated theorem precondition.

Minimal fail-closed fix: equal represented endpoints, finite positive represented q^3 widths, finite occupation and raw number sums, reject erased nonempty input, relative 3e-12 number check. Existing overlap algorithm/Pauli bounds unchanged. No artificial extrapolation or clipping. [Draft fork correction #7](https://github.com/knowledgemystery-ai/Dark-Matter/pull/7), head c4318623ab3c8e4d4714732bc6872a4e18f7480d, exact read-only mirrored base 90c141722376dab64e4cd10422d545474817787c. Tested candidate blobs ad68ca18d6fcbfb06a243357c76bcca06f559123 and d3baf05119d4542366c0f377601be8549a098ded matched published blobs.

Old: 5 failed, 10 passed, 1 deselected (3 unequal domains; 2 invalid represented volumes). Candidate: 15 passed, 1 deselected. Four scale controls 1e-30,1e-14,1,1e30 agree with analytic overlap [1,7/26,0] and relative number conservation (rtol 2e-14). Combined local #40 and fork #7: 31 passed, 1 deselected. The deselected actual resonant-parent integration test requires additional solver dependencies not fetched in this isolated workspace. No claim of full coupled solver/FRW/CLASS verification. No historical source corruption demonstrated.

## Reproduction

Use isolated workspace; copy the four original files from pinned PR #1, verify their blob hashes, then run the original/candidate test files in the respective correction versions. Run `python -m pytest -q tests/test_pauli_energy_bounds.py` and `python -m pytest -q tests/test_parent_q_remap.py -k 'not actual_resonant'`. Combined run uses both nonoverlapping patches; `python -m pytest -q tests/test_pauli_energy_bounds.py tests/test_parent_q_remap.py -k 'not actual_resonant'`. For alternate oracle, copy pinned original pauli_energy_bounds.py as old_pauli.py into an isolated working directory, put candidate pauli_energy_bounds.py and parent_q_remap.py in kinetics/, and run `PYTHONPATH=kinetics python replay_pauli_oracle.py`. No GitHub Actions computation. Raw verbose local pytest logs not uploaded; exact failure classes/cases, executed test source and nine oracle rows are preserved.

## Status and next action

Both defects FIXED_PENDING_CHECK; no independent acceptance or merge. Do not infer physical validity from synthetic numerical examples. Review both exact proposed patches independently; run full resonant-parent and downstream split-step/Pauli repair regressions, especially confirm all callers supply exactly shared endpoints. Separate issue for future audit: scale-aware accuracy of the optional artificial energy-transfer routine, which still uses absolute tolerances (not changed or certified here). Do not merge divergent parallel registers or rewrite canonical NEXT_ACTION without reconciliation. Namespaced IDs avoid numeric collisions. No new external Issues.

## Access and session receipt

First correction published directly; subsequent upstream branch/blob writes returned 403 despite reported push permission. Two cross-repository PR calls failed internally; readback found no created PR after first attempt. Authorized fork could read both exact source commits and accept writes. Created pinned comparison base refs only in fork and fork draft correction, plus checkpoint branch based on canonical audit SHA. No main/source history edits. No evidence that owner intervention is needed to continue via fork, but cross-repo integration remains pending.

Run ID DM-AUDIT-PAULI-REMAP-20261129-1644Z; platform start 2026-11-29 11:44 America/Toronto (16:44 UTC, minute precision). First exact clock 2026-11-29T16:45:27Z. Last confirmed scientific execution 2026-11-29T16:50:03Z (4m36s measured interval between exact clocks; not an active-time measurement). Actual active duration not separately measured. Session closing publication/readback follows; no claimed 30-minute duration. Bounded stage completed with two reviewable fixes; independent acceptance/full integration and upstream write route pending. No background work implied.

### Closing receipt

2026-11-29T16:51:18Z (11:51:18 EST): closing clock after readback of [checkpoint fork PR #8](https://github.com/knowledgemystery-ai/Dark-Matter/pull/8), [fork correction #7](https://github.com/knowledgemystery-ai/Dark-Matter/pull/7) and [upstream correction #40](https://github.com/IskanderAbdullin/Dark-Matter/pull/40). All three open/draft, exact pinned bases and heads confirmed; oracle script and JSON blob hashes matched the local replay. From first exact clock 16:45:27Z to closing clock: 5m51s measured session interval; since minute-precision platform start 16:44Z approximately 7 minutes elapsed. Exact active duration not measured separately; final receipt write/readback follows the closing clock. The 30-minute target was not reached in this bounded chat invocation. Status: two scoped repairs published, scientific acceptance and canonical integration pending. No claim of completion of the overarching audit. Next: independently review #40/#7 and run full downstream regression with exact shared-domain inputs; reconcile fork checkpoint and other parallel audit records when upstream access permits.
