# DM-AUDIT-002 — Intermediate held upper union, historical receipt replay

2026-11-29. Follow-up to [DM-AUDIT-001](../DM-AUDIT-001/REPORT.md). Source: upstream PR #2 head 5c75413ce8f40073cf4951ae3dec48ec89d16db7, [historical upper join claim](https://github.com/knowledgemystery-ai/Dark-Matter/blob/5c75413ce8f40073cf4951ae3dec48ec89d16db7/kinetics/EARLY_POLE_NATIVE_D8_LAST_UPPER_GAP_COMPLETE.md). Using actual bytes fetched via GitHub, alternate JS SHA-256, DEFLATE and BigInt rational arithmetic independently verified all four input digests against the archived output. Confirmed exact adjacent interval boundaries [3e-6, 1e-5, 1.0689130895889085e-5, 1.5e-5], common held occupation 2.586253803697513e-9, 8 panel IDs 149–156 and manifest identity sets 32/64 with valid SHA-256 strings (not raw node hashes). Both actual receipt drift values 9.803269307440132e-14 and 9.814371537686384e-14 satisfy 6e-5. All seven admitted moments' exact lower and upper rational sums, strict signs and outward binary64 boxes match. D2 remains number-only.

| Input file in kinetics/results | Blob | Uncompressed SHA-256 |
|---|---|---|
| early-pole-native-d8-8to10-joined-companion-2026-11-28.json | 52c10d1ccbcb95e057e4974a64aae5a57a6d63e2 | 42bd6214d346c40ae2a2643a8b366658d5e5dad2d6464824f4bd2639ee59ace1 |
| early-pole-native-d8-last-upper-gap-older-ledger-2026-11-28.json | 92f46a4b4714af1e54a4a25c500cc8a8ab85122f | 1c0088a431984f709778eee6e17e7646ad61a77eae77fe5c4e9ec91a7f301287 |
| early-pole-native-d8-last-upper-gap-only-2026-11-28.json | 36a98b3de0ef8c8790a29749e1e3916bb82bfacc | 70a30cfd353cf221886cc1201e7089b15c3dc0d5869471e3d6fc081e6a6e0b7b |
| early-pole-native-d8-panel-sign-ledger-2026-11-28.json.gz | 67bef27b4f7f51bab26eeb9e82eade71abb51a41 | c50b451b64c868eb6872d5e48f85271186982dbc7db27560cf79d044cb20e472 |
| early-pole-native-d8-complete-upper-union-2026-11-28.json | 0773d3f3c3163b9dee83c215333410ac6a0f1588 | 5716987fcea786b92fcbb72b434a482603b9c1212fafa9d30cf911fa7a2dfaeb |

| Chart | Moment | Verified box |
|---|---|---|
| D2 | Number | [-1.771972203695427e-16,-1.7719722036909042e-16] |
| D4 | Number | [8.826455094561105e-18,8.826455094573425e-18] |
| D4 | Energy | [7.632132075479304e-21,7.632132075489962e-21] |
| D4 | Centered energy | [8.527802930877725e-26,8.52780293089016e-26] |
| D8 | Number | [3.702341653616577e-18,3.702341653619201e-18] |
| D8 | Energy | [3.186622419251631e-21,3.1866224192538858e-21] |
| D8 | Centered energy | [3.704267587139624e-26,3.704267587142418e-26] |

Replay procedure: for each admitted level select the lower `contiguous_3to10_net_boxes`, matched old `weighted_held_per_moment.observed_held_net` (D2/D4) or new `held_weighted_observed_net_bound_by_moment.exact_observed_bounds` (D8), and the matched upper `observed_moments.summed_exact_rational_bounds`. Parse rational strings exactly, JSON numeric endpoints as exact binary64 rational values, sum the lower and upper endpoints independently. Compare with `by_level.joined.exact_accumulated_inputs`, ensure sign and float box enclosure. The historical original command is in [replay guide](https://github.com/knowledgemystery-ai/Dark-Matter/blob/5c75413ce8f40073cf4951ae3dec48ec89d16db7/kinetics/D8_LAST_HIGH_GAP_COMPLETE_REPLAY.md). JS receipt arithmetic executed; full original Python CLI byte-for-byte output and raw angular recomputation were NOT run.

D-001: the newly pinned index-2 SHA matches this actual archive, as do the three existing pins; correction changes no historical data. No corruption found in these checked receipts. Draft [correction PR #4](https://github.com/knowledgemystery-ai/Dark-Matter/pull/4) remains FIXED_PENDING_CHECK, pending independent researcher review and raw-node checks. This is a nested evidence chain (two bounded claims, 14 moment rows), not 14 physical claims. No physical convergence inferred.
