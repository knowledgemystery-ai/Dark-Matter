# DM-AUDIT-004 — Historical external BEST evidence and a false-positive 2×2 gate

2026-11-29 UTC; [PR #1](https://github.com/IskanderAbdullin/Dark-Matter/pull/1) head 90c141722376dab64e4cd10422d545474817787c, base ea6ec461997600d5f00bf244ea808607d40ef8dd. Continued directly from DM-AUDIT-003 rather than repeat the same node checks.

## Actual workflow evidence, not fixtures

Read GitHub REST run metadata, jobs, historical logs and artifacts listing for:
- [run 44916394684, job 136882814159](https://github.com/IskanderAbdullin/Dark-Matter/actions/runs/44916394684/job/136882814159), 2026-11-21, workflow .github/workflows/best-independent.yml, head 5dda3dbc8a4abfbc2abb1dcd02b4bad696fb0f3f: completed success. Logs show checkout/test of BEST c70875be714e7a6bc6d38578c34bb0dc9f5aefa9, execute four cases, actual comparator JSON and separate equilibrium execution, artifact upload ID 14711796884.
- [run 44924314432, job 136906934521](https://github.com/IskanderAbdullin/Dark-Matter/actions/runs/44924314432/job/136906934521), 2026-11-21, workflow .github/workflows/best-frw-massive.yml, head ba58b4191175805669af4999ce0c91d0cf70b972: completed success. Logs show pinned external solver, actual 4/8/16/32 exprb2 runs, summaries with positive n and N0, charges, pressure-work residuals, artifact upload ID 14715465849.

Both artifacts lists are empty at current inspection, beyond stated seven-day retention; ZIP files not recovered. Historical jobs/logs are available and distinct from pytest synthetic fixtures. No fresh BEST execution or Actions run initiated. Evidence is historical execution and printed values, not complete archived raw JSON or independent certification of the solver implementation.

### Vacuum and thermal equilibrium (C-004)

Permanent summary [best-independent-2026-11-21.json](https://github.com/IskanderAbdullin/Dark-Matter/blob/90c141722376dab64e4cd10422d545474817787c/kinetics/results/best-independent-2026-11-21.json), blob 3872a79262ae68e8cc83a5ada753102fd4f02b42. Compared actual job log lines at 14:55:33.3742–33.3746 UTC to all four rows; all 12 printed fields agree exactly as binary64 numbers. Recomputed all four signed number errors from archived number rates divided by target 0.016495908459583906 minus 1; exact matches.

| Grid | neval | Phi signed relative error | Parent energy signed relative error | Normalized total energy residual |
|---:|---:|---:|---:|---:|
| 28 | 3000 | -0.00025490501474889626 | 0.003992923849569507 | 0.003999890037594731 |
| 28 | 12000 | -0.0002712800263021675 | 0.003998184600029875 | 0.0040217297741557785 |
| 56 | 3000 | 0.000024275662837913714 | -0.000022672219916697323 | 0.000049065791722942745 |
| 56 | 12000 | -0.000006303315864819581 | 0.0000062577283681530815 | 0.000021595859025511886 |

All three equilibrium net/gross ratios match printed values at 14:55:34.825–34.826 UTC: chi1 2.3623386606748314e-5, phi 2.3447743871981434e-6, chi2 3.402147982213165e-6. Sum of stored three energy derivatives recomputed exactly to -2.006537602647028e-6. This confirms bounded preliminary historical evidence, not seed variance, qmin/qmax convergence, full FRW or physical freeze-out. At 28 bins increasing neval fourfold does not remove ~0.4% parent energy error.

### Prescribed RD FRW convergence (C-005)

Permanent summary [best-frw-exprb2-real-2026-11-21.json](https://github.com/IskanderAbdullin/Dark-Matter/blob/90c141722376dab64e4cd10422d545474817787c/kinetics/results/best-frw-exprb2-real-2026-11-21.json), blob eb59d0322eac0e40de1b1944aa55d74f057b1918. At 16:25:00.2917–00.2928 UTC all 16 printed fields (n_phi, N0, absolute pressure-work closure and charge1 for each of four runs) match permanent summary exactly. Charge2 log values in step order are -6.901232967539929e-12, -4.2112773286548413e-11, -4.749670310396178e-11, -3.627660554186518e-11. Exact soft f(qmin) decimals are NOT printed in accessible log, and the tree contains only the compact summary for this named series, not its raw four histories. Do not elevate those f values to raw-log-confirmed evidence.

Recomputed observed orders from adjacent differences p=log2(|u_N-u_2N|/|u_2N-u_4N|), without fitting a desired order:
| Quantity | p(4,8,16) | p(8,16,32) | Evidence status |
|---|---:|---:|---|
| total n_phi | 3.2668238082075427 | -0.32826931141513377 | log-confirmed numbers, no stable order |
| soft f(qmin) | 2.303377258965704 | 2.3394905409948454 | summary arithmetic only |
| N0 | 2.589878392992689 | 2.3722087899170687 | log-confirmed numbers, observed trend only |
| pressure-work residual | 1.999054214364357 | 1.998235058292999 | log-confirmed numbers |

Absolute residual ratios give orders 1.9982922412219528, 1.996012332576437, 1.9893890383207866. Stored f32 / analytic - 1 = -6.0621394577742294e-5 exactly matches summary; analytic reference not independently recomputed this round. The total-number last difference grows (8.405042227976451e-12 to 1.055258378712654e-11), explicitly negative evidence against assigning stable second order to every moment. No contradiction of the existing restricted soft-occupation claim, but original raw histories are missing. Neither timestep pattern nor historical execution certifies physical convergence or zero-mode/CLASS.

## D-002 — confirmed fail-open marginal-count gate

Pinned [best_source_comparison.py](https://github.com/IskanderAbdullin/Dark-Matter/blob/90c141722376dab64e4cd10422d545474817787c/kinetics/best_source_comparison.py), blob dc1da6968c9ec7eb2388ad3457d8864c749d55e7. Its evaluate_records checks at least 2 different grids, 2 neval values, >=4 records, same physics and all individual passes; it does not require actual crossed coverage. This permits duplicate diagonal settings or nonrectangular sets to pass. A distinct pair count alone is also insufficient. This is a diagnostic logic defect (P1), not evidence that genuine historical 2×2 run failed. Comparator explicitly cannot authenticate fabricated JSON; do not claim new cryptographic authentication.

Correction: two distinct grids must share at least two distinct sample counts. Keep existing same-physics and all individual thresholds unchanged; record distinct pair count and complete 2×2 coverage. Extra valid settings and repeats are allowed; they cannot substitute for a missing rectangle. New draft [correction PR #27](https://github.com/IskanderAbdullin/Dark-Matter/pull/27), base PR #1 head, commit ff72bed8edbbb49def1f3a9170c97271ddc3a0a6. Re-read confirmed open draft, mergeable, exactly 2 changed files (comparator + regression tests). No merge or edit of original PR branch.

### Local test receipt

Python 3.13.5 isolated execution of exact evaluate_records source extracted from original GitHub base64 file bytes (SHA-256 b722381885b6872d624afe32436dff95d76299cc7a1c01872ad228c80068c641). An initial manual full-file copy did not match Git blob and was not used as evidence; exact function was subsequently extracted from base64 bytes and run. The patched function SHA-256 50496af0f2583f6738569d9ae2d4f5afe907fb2e80e1ce13cf8addf56076df9f matches the re-fetched remote patched section. The local test substitutes inspect_record with identity on synthetic prevalidated records, isolating the aggregation logic, not external solver validation. [Replay script](run_gate_checks.py). To reproduce, extract source substring from def evaluate_records( up to but excluding newline before def main(): from original pinned source, save as gate_original.py (including trailing two newlines), run python run_gate_checks.py in same directory.

```
original_sha256 b722381885b6872d624afe32436dff95d76299cc7a1c01872ad228c80068c641
patched_sha256 50496af0f2583f6738569d9ae2d4f5afe907fb2e80e1ce13cf8addf56076df9f
diagonal duplicates old= True new= False expected= False pairs= 2
four distinct but no rectangle old= True new= False expected= False pairs= 4
historical settings full rectangle old= True new= True expected= True pairs= 4
complete rectangle with duplicate and extra old= True new= True expected= True pairs= 5
empty old= False new= False expected= False pairs= None
three settings old= False new= False expected= False pairs= 3
PASS: 8 targeted aggregation cases, 2 old false positives reproduced. Synthetic validated-check fixtures only.
```

The two additional assertions test individual failure and mixed physics. The PR contains integration-style pytest regression cases using existing synthetic fixtures; full repo pytest was not run. Draft correction remains FIXED_PENDING_CHECK, pending full target-module tests and separate independent reviewer. Existing historical 2×2 settings really form a complete rectangle, so no historical values are changed or withdrawn.

## Next action and timing

Review PR #27 independently and run full target-module tests in isolated checkout when source and dependencies can be obtained. Do not run GitHub Actions for new computation. Continue separate PR #1 FRW qmin / kinetic or main claim audit while review is pending. Raw artifact retention is a future reproducibility improvement: preserve actual histories where authorized, with pinned hashes and a durable receipt; do not recreate the expired ZIP or conflate summary data with raw run evidence. No serious owner-only blocker identified; partial provenance and review limits recorded.

Run ID DM-AUDIT-20261129T1535Z-003-004. Direction: PR #2 stored-node aggregation followed by PR #1 external evidence and crossed-coverage repair. Platform start 2026-11-29 15:35 UTC (minute precision); first measured clock 15:35:39Z; previous checkpoint measured 15:38:17Z; last measured clock before final record publication 15:42:39Z. Confirmed measured session interval 7m00s, separately instrumented active duration not available; publication/verification after last mark excluded. Status: two bounded cycles completed and records/isolated draft correction saved; project active, independent checks pending. Target 30 minutes not reached; this chat completes the two verified cycles and does not execute after response. No unmeasured time or separate reviewer PASS asserted.
