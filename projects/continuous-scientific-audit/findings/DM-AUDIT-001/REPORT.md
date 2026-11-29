# DM-AUDIT-001 — Held cold-support receipt verification and provenance repair

Date: 2026-11-29. Source: [upstream PR #2](https://github.com/IskanderAbdullin/Dark-Matter/pull/2), head `5c75413ce8f40073cf4951ae3dec48ec89d16db7`. Main and both upstream PR head/base refs agree with the initial snapshot. Recursive PR #2 head tree: 7,235 entries, not truncated; this is not a claim count. Decision map [source](https://github.com/knowledgemystery-ai/Dark-Matter/blob/5c75413ce8f40073cf4951ae3dec48ec89d16db7/kinetics/INDEPENDENT-EARLY-POLE-DECISION-CHECKPOINT-2026-11-28.md) was read. First-major-paper project excluded.

## Bounded claim C-001: exact finite held join
At the chosen held occupation 2.586253803697513e-9 and q=[1e-6,1.5e-5], D2 number loses; all three admitted D4 and D8 moments gain. No D2 energy is admitted. Source: [reported claim](https://github.com/knowledgemystery-ai/Dark-Matter/blob/5c75413ce8f40073cf4951ae3dec48ec89d16db7/kinetics/EARLY_POLE_NATIVE_FULL_COLD_SUPPORT.md) and [receipt](https://github.com/knowledgemystery-ai/Dark-Matter/blob/5c75413ce8f40073cf4951ae3dec48ec89d16db7/kinetics/results/early-pole-native-full-cold-support-2026-11-28.json).

Executed an alternate JavaScript BigInt rational implementation on the actual four immutable files fetched through GitHub (base64 decoding, independent DEFLATE decompression and SHA-256 for the gzip input; direct hashing for the others). All three input SHA-256 values match the frozen values in the final receipt. Verified identical held occupation, exact adjacent domains, 36 panel IDs, two manifest name sets (144/288 entries; hash syntax), and both reported lower D8 drift values 2.5368596112684827e-13 below 6e-5. This checks receipt metadata, **not** raw node contents. For all seven moments both exact input endpoints equal those in the corresponding final record; exact rational endpoint sums, strict signs and outward binary64 rounding agree.

| File in kinetics/results | Git blob | SHA-256 of uncompressed bytes |
|---|---|---|
| early-pole-native-cold-lowest-signed-moments-2026-11-28.json | 87f2f5dcd2836e6ca5ae454f4a396624246d6a1b | 987ae6727957c1acd5e595ef1b9d24f74885d82246b6c305a1b9de631bf96104 |
| early-pole-native-d8-lowest-complete-2026-11-28.json.gz | aa99dea927c77cf8c2587dee3125f98d1e07abd4 | 37723fe26fda39ab498f600fd618daf2150a16639670db68eb2c36ce2b41a29d |
| early-pole-native-d8-complete-upper-union-2026-11-28.json | 0773d3f3c3163b9dee83c215333410ac6a0f1588 | 5716987fcea786b92fcbb72b434a482603b9c1212fafa9d30cf911fa7a2dfaeb |
| early-pole-native-full-cold-support-2026-11-28.json | 6b368a00c918e4146e4fe13d23cc46e6c0fc54c6 | 0bc0e13498d51a399a2d2d81e35808a8f7a4b7b6f9cf747458d7291deb813000 |

| Chart | Moment | Verified displayed enclosing box |
|---|---|---|
| D2 | Number | [-1.9825290009382634e-16,-1.9825290009335753e-16] |
| D4 | Number | [1.0350532131359548e-17,1.0350532131375484e-17] |
| D4 | Energy | [8.949975209931189e-21,8.949975209944974e-21] |
| D4 | Centered energy | [9.162034340873211e-26,9.162034340887203e-26] |
| D8 | Number | [4.2269544377379665e-18,4.2269544377407776e-18] |
| D8 | Energy | [3.6381559948450955e-21,3.638155994847512e-21] |
| D8 | Centered energy | [3.924092793989742e-26,3.9240927939926094e-26] |

Status: SUPPORTED_WITH_SCOPE for receipt-level arithmetic only. The [replay helper](verify_join.py) expresses the same independent arithmetic checks using Python standard library; the executed real-data check was JS, not this helper. Run helper with the pinned source checkout's kinetics/results path. Neither independent researcher approval, physical evolution, continuum/spatial convergence, external solver nor raw angular-node replay is claimed. Container raw.githubusercontent.com DNS lookup failed; connector worked instead.

## Defect D-001 (P1 provenance)
Original [upper union reducer](https://github.com/knowledgemystery-ai/Dark-Matter/blob/5c75413ce8f40073cf4951ae3dec48ec89d16db7/kinetics/early_pole_native_d8_complete_upper_union.py), blob 6428b4c3a1c77615af52f3dc249c4fbedee6257e, hashes four inputs but enforces only indices 0,1,3. A changed index 2 can retain metadata and alter the joined sign. Python 3.13.5 synthetic fixture pins other files to their fixture hashes; unchanged D8 number [3,3] (+1), changed final-gap number [-9,-9] produces [-7,-7] (-1) with original implementation. Regression expecting ArithmeticError failed (1/1) on original. Fix adds the exact historical fourth receipt SHA-256 (index 2), leaving arithmetic/tolerances/archived inputs unchanged. Independently hashed real [new gap](https://github.com/knowledgemystery-ai/Dark-Matter/blob/5c75413ce8f40073cf4951ae3dec48ec89d16db7/kinetics/results/early-pole-native-d8-last-upper-gap-only-2026-11-28.json) (12,247 bytes, blob 36a98b3de0ef8c8790a29749e1e3916bb82bfacc), SHA-256 70a30cfd353cf221886cc1201e7089b15c3dc0d5869471e3d6fc081e6a6e0b7b, matches the archived upper union's third hash. The later final join already pins the upper union; no evidence of corrupted archived scientific data.

Correction: [draft fork PR #4](https://github.com/knowledgemystery-ai/Dark-Matter/pull/4), parent pinned source, head c5fceeb67d688e5a698f322213e3dd4e4cd9222e. Reproduction: from kinetics/ run `python -W error -m unittest -v test_early_pole_native_d8_complete_upper_union test_gap_pin`. Actual patched local result: 3 tests OK (two original and one new). Remote blobs match tested source 7a5abcb807f3ef20f24007b3f1f85e3dea60339b and test 9c8d7d16382dba20e06280291be48fce8fc5a99d. No merge, no changes to active source branch. Status FIXED_PENDING_CHECK: separate reviewer and real historical upper replay still pending. Synthetic counterexample is not physical evidence. See [next action](../../research-control/NEXT_ACTION.json).

Active-time target was 10 minutes; exact active work time not measured, no claim of target completion. No new independent reviewer was available in this run.
