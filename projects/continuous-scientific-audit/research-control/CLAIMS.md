# Claim register

Total inventory unknown; 6 mapped and reviewed bounded claims (including three nested D8 claims); receipt rows and 96 nodes are not distinct physical claims.

| ID | Source and scope | Status | Evidence and next trigger |
|---|---|---|---|
| C-001 | PR #2 pinned head 5c75413ce8f40073cf4951ae3dec48ec89d16db7, finite held [1,15]×10⁻⁶: D2 number−; D4/D8 three admitted moments+ | SUPPORTED_WITH_SCOPE (receipt arithmetic only) | [DM-AUDIT-001](../findings/DM-AUDIT-001/REPORT.md); re-open on changed input or raw-node mismatch. No physical convergence or independent reviewer certification. |
| C-002 | PR #2 pinned head, finite held [3,15]×10⁻⁶, three adjacent blocks, D2 number−; D4/D8 three admitted moments+ | SUPPORTED_WITH_SCOPE (receipt arithmetic only) | [DM-AUDIT-002](../findings/DM-AUDIT-002/REPORT.md); verify raw nodes and independent review. |

| C-003 | PR #2 pinned head, D8 exact final-gap [1e-5,1.0689130895889085e-5] | SUPPORTED_WITH_SCOPE (stored angular nodes, frozen aggregate and provenance) | [DM-AUDIT-003](../findings/DM-AUDIT-003/REPORT.md); 96/96 digests, raw and weighted sums to roundoff, positive three held net signs; no fresh angular recomputation or independent approval. Reopen on source/receipt changes. |

| C-004 | PR #1 90c141722376dab64e4cd10422d545474817787c, historical vacuum and thermal detailed-balance BEST runs | SUPPORTED_WITH_SCOPE (actual job logs, limited diagnostic agreement) | [DM-AUDIT-004](../findings/DM-AUDIT-004/REPORT.md); 12 errors and 3 equilibrium ratios match, no full raw artifact or MC/grid convergence. D-002 gate defect does not invalidate real 2x2 series. |
| C-005 | PR #1 pinned head, historical prescribed RD FRW exprb2 4/8/16/32 | SUPPORTED_WITH_SCOPE (logged n, N0, charges and pressure-work; soft f summary arithmetic only) | [DM-AUDIT-004](../findings/DM-AUDIT-004/REPORT.md); 16 printed fields match, pressure-work order ~2, total n not stable order; no raw histories or physical convergence. |
| C-006 | PR #1 90c141722376dab64e4cd10422d545474817787c, historical 3-cutoff RD FRW qmin scan, tΓ=4e-5 | SUPPORTED_WITH_SCOPE (24 logged fields; finite early qmin scaling) | [DM-AUDIT-005](../findings/DM-AUDIT-005/REPORT.md); no raw histories, independent charge verification, simultaneous grid/time/MC convergence or physical BEC exclusion. Re-open on changed data or source. |

| C-PAULI-1644 | PR #1 90c141722376dab64e4cd10422d545474817787c: finite-shell rearrangement bounds at small N | CONTRADICTED (original implementation, manufactured domain); candidate locally supported | [DM-AUDIT-PAULI-REMAP-20261129-1644Z](../findings/DM-AUDIT-PAULI-REMAP-20261129-1644Z/REPORT.md); 9 alternate analytic vertex cases; reopen on source change or independent review. |
| C-REMAP-1644 | Same pinned PR #1: overlap conserves number on a shared global q domain | SUPPORTED_WITH_SCOPE (mathematical theorem; old input gate contradicted) | [DM-AUDIT-PAULI-REMAP-20261129-1644Z](../findings/DM-AUDIT-PAULI-REMAP-20261129-1644Z/REPORT.md); disjoint domain old loss; candidate analytic overlap at four scales, full integration pending. |
