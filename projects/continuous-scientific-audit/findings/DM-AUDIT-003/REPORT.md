# DM-AUDIT-003 — Frozen D8 final-gap raw-node provenance and moment replay

Date 2026-11-29 UTC. Audit branch snapshot af68300cbba24b868662ec22e69e137e768ddd2f. Source: [upstream PR #2](https://github.com/IskanderAbdullin/Dark-Matter/pull/2), head `5c75413ce8f40073cf4951ae3dec48ec89d16db7`, base and main `f77e75a43e99f03c5ae4dc1d732731bbb9ba3fca`; PR #1 unchanged head `90c141722376dab64e4cd10422d545474817787c`. The fork [draft repair PR #4](https://github.com/knowledgemystery-ai/Dark-Matter/pull/4) is still open, head `c5fceeb67d688e5a698f322213e3dd4e4cd9222e`, no separate reviewer records returned. No merge or source edit.

## Intention and executed procedure

Follow the previous checkpoint, starting with the highest-priority remaining raw-node provenance gap. Fetch immutable binary blobs via the GitHub connector, decode base64, decompress gzip/DEFLATE in the isolated JavaScript computation environment, verify CRC32/ISIZE and SHA-256 (known-answer test for abc passed), then parse the JSONL. Compare exact line bytes including newline to the receipt manifest and exact embedded record bytes to each embedded digest. Recompute raw and weighted 3×3 moments per panel in binary64 using a separately written scalar loop. The first hash/replay command failed before execution due to a JS declaration syntax error; corrected and reran successfully. No results from the failed command were used. Direct container network access failed DNS; the actual data retrieval and arithmetic below nevertheless succeeded through the connector. This is a working-auditor cross-check, not an independent reviewer approval.

Pinned inputs under [kinetics/results](https://github.com/knowledgemystery-ai/Dark-Matter/tree/5c75413ce8f40073cf4951ae3dec48ec89d16db7/kinetics/results):

| File | Git blob SHA | Verified SHA-256 of uncompressed bytes |
|---|---|---|
| fine-d8-last-upper-gap-nodes-mesh1-2026-11-28.jsonl.gz | 1dec7b9e40e5b30812cf972d7d6368bba82d7ec1 | 4f7c19d4bbb619da21571744ecaf00cadfe720b5afa819aa104eddf3d6557b4f |
| fine-d8-last-upper-gap-nodes-mesh2-2026-11-28.jsonl.gz | b3c1243470ca8dee27398538e1637013c4fec4f4 | d4790bcbfac0f865d88aa8076d164ec6998e4671316ae591977e7387ce3f6af9 |
| early-pole-cell-endpoint-fine-d8-x05-state-2026-11-28.json.gz | a49b0f55c1cc2fa417523c92fef63747eead3f7e | 3fdf9924e6bce5ddbc382eb86ec5a7f1b87820af21519edacae7ea530112d2ed |
| early-pole-spectrum-fine-m06-2026-11-26.json.gz | 705a73c8103494254794548fbba62a1ff4556f69 | 87f5eb1537bfc5038275aa6e89ed0b21c89db8b84cb963deac4e09e70eeba53c |
| early-pole-native-d8-8to10-weighted-only-2026-11-28.json.gz | e5e4d19ca077a8cf1811e69e866e58c27b404ce8 | e53f1794fe699864644d45ce639a0735ae41ff916c8b3622fe9aaac73ec4caff |
| early-pole-native-d8-last-upper-gap-only-2026-11-28.json | 36a98b3de0ef8c8790a29749e1e3916bb82bfacc | 70a30cfd353cf221886cc1201e7089b15c3dc0d5869471e3d6fc081e6a6e0b7b |
| early-pole-native-d8-last-upper-gap-plan-2026-11-28.json | 28c4c982aea62a59eba6725269ab9e4d4cf8b389 | da9479b07b27f8d24827c32ddb58d683fcb5ec6695d5437e9ebb60473bcabc8f |
| early-pole-native-d8-last-upper-gap-canary-2026-11-28.json | 328d3f5fa5fcc06c8c0c6abd4e3564b3c8e7be57 | f9d5f57d71023a25c3104a66e35dc223cb720e7c6163f36d3a790eccf07b117f |

## Observed results

| Check | Mesh 1 | Mesh 2 |
|---|---:|---:|
| Compressed bytes | 4775 | 8217 |
| Uncompressed bytes | 68448 | 136979 |
| Records / manifest SHA-256 matches / embedded SHA-256 matches / correct identity | 32/32/32/32 | 64/64/64/64 |
| Maximum node affine closure error | 4.551914400963142e-15 | 4.440892098500626e-15 |
| Maximum sum of panel weights relative error | 0 | 2.220446049250313e-16 |
| Maximum raw total relative error vs receipt (all 9 elements) | 2.220446049250313e-16 | 2.220446049250313e-16 |
| Maximum weighted total relative error vs receipt (all 9 elements) | 1.1102230246251565e-16 | 2.220446049250313e-16 |
| Maximum weighted affine panel closure error | 1.7763568394002505e-15 | 1.1102230246251565e-15 |
| Maximum weighted centered energy closure error | 3.3306690738754696e-16 | 3.3306690738754696e-16 |

Compressed SHA-256: mesh1 `3aa73c60845576ec852aaeb3a473606bc0bca8728b2642685cb1774a0536f140`; mesh2 `eb42df89c5eaefb547579dc1cf8a81a15cbde7acb680f73a617adf5a36329779`. Every node had a finite positive angle triple, positive weight, correct scope, panel, node, mesh, plan and canary hash; contracts constant within each mesh and equal between meshes except mesh field. All eight panel boundaries matched the frozen plan exactly, contiguous over [1e-5,1.0689130895889085e-5]. D8 state counts [67,1792,1952], scalar edge count 68; every panel belongs to scalar bin index 26, frozen scalar occupation 761431766.8990946. This is distinct from diagnostic held photon occupation n=2.586253803697513e-9.

Across both meshes, raw and weighted paired component drift was 9.836575998178887e-14 (max over all panel and summed matrix elements), versus archived raw 9.814371537686384e-14 and weighted 9.803269307440132e-14. The differences are at rounding scale. All pass the existing 6e-5 mesh gate. Replayed held net bounds in binary64 (not exact rational equality):

| Moment | Approximate replay [lower,upper] | Archived enclosure | Max relative difference |
|---|---|---|---:|
| Number | [8.123859663780861e-25,8.123859663790274e-25] | [8.1238596637808745e-25,8.123859663790271e-25] | 1.6653345369377348e-15 |
| Energy | [6.992666723005333e-28,6.992666723013417e-28] | [6.992666723005331e-28,6.992666723013413e-28] | 4.440892098500626e-16 |
| Centered energy | [5.047812055777306e-32,5.047812055783085e-32] | [5.047812055777301e-32,5.047812055783086e-32] | 8.881784197001252e-16 |

Both endpoints strictly positive in all three replays.

### Source custody

All nine source module SHA-256 values stored in node contracts and the separate worker hash matched the actual pinned Git blobs, including the geometry module restored by the [source-custody correction](https://github.com/knowledgemystery-ai/Dark-Matter/blob/5c75413ce8f40073cf4951ae3dec48ec89d16db7/kinetics/EARLY_POLE_NATIVE_D8_LAST_UPPER_GAP_SOURCE_CUSTODY.md).

| Module | Verified Git blob SHA |
|---|---|
| early_pole_endpoint_continuum_cold_band_pilot.py | 60d41db5b570a32b52b2ee1c4bab46c1466b2ab1 |
| early_pole_native_cold_cross_factors.py | 08dc8297a86d9c118d02ee7e33a31b3cc9e631b9 |
| early_pole_native_d8_8to10_weighted_run.py | 9b068b0ee2955e963290e0d51db69f4aec08381f |
| early_pole_native_d8_last_upper_gap_canary.py | 16ee1192dd29148b35d4919ea1637276fd678445 |
| early_pole_native_d8_last_upper_gap_plan.py | fc4ac432777743817404444c7be931f7ed7ff14e |
| early_pole_native_d8_planned_upper_real.py | 4a1c1cfef44be20a4e8e82cd59e5fe406b3806fa |
| finite_mass_qed_timelike_pole_angular_reference.py | 4c85b13d30f3f9332ea02735e146c1124afb0fce |
| finite_mass_qed_timelike_pole_batched_absorption_reference.py | 4fb5bf2266be5ab271e6f945d3286c6d54f7638c |
| finite_mass_qed_transverse_real_pauli_reference.py | 363b22cc3143075d8e08c064ddbb62e9f6d33a8c |
| early_pole_native_d8_last_upper_gap_weighted.py | 4a528645237da2a1027ef30b65dff70a02757736 |

### Reproduction algorithm

For each row, read `record.contract` and `record.angle=[F,B,D]`. Check the exact line SHA-256 against `node_file_sha256[mesh-1][filename]` and hash the literal bytes of the record object, before the trailing `,"sha256":` field. Read the scalar edges from the pinned fine spectrum, and the occupation from the first 67 elements of the pinned D8 state. The CellChart retains the original scalar grid. Assign each panel only to a single scalar cell with both boundaries inside it. Set E=hypot(q,m), w=weight*q*q/E, and u=(1,E,q*q/(E+m)). Accumulate w*u_i*v_j per node, with v=(F,B,D) for raw and v=((1+f)*F,f*B,F+f*D) for weighted. Sum the eight panel matrices; compare with archived matrices elementwise. For each moment, sum n*min(Dweighted_1,Dweighted_2)-max(Bweighted_1,Bweighted_2) over panels for lower; reverse min/max for upper. Compare with archived bounds allowing roundoff and check strict signs. Compare source digests against `source_sha256_by_module` and worker hash. Use pinned plan and receipt hashes; never replace exact archive or widen mesh gate.

## Scope and next step

C-003 supported with scope: actual stored angular records, input provenance and frozen final-gap numerical aggregation. This is a nested subclaim of C-001/002, not evidence of independent physical convergence. No fresh angular integrations, no full original Python CLI byte-identical replay, no separate independent researcher review; the original canary/preceding angular calculations were not rerun. D-001 remains FIXED_PENDING_CHECK (draft PR #4), no verified fix count increase. No new defect confirmed. Move to PR #1 actual external BEST verification and FRW convergence while awaiting separate review; no redundant repeat of completed arithmetic without source change. Full angular rerun remains a separate gated task.

## Timing

Platform start reported 2026-11-29 15:35 UTC (minute precision); first measured clock 15:35:39Z; last measured clock before recording this checkpoint 15:38:17Z. Confirmed wall interval 2m38s; active duration not separately instrumented. Record saves and subsequent actions not included in that interval. 
