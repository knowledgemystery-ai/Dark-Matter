# Claim register

Total inventory unknown; 3 mapped and reviewed nested bounded claims; receipt rows and 96 nodes are not distinct physical claims.

| ID | Source and scope | Status | Evidence and next trigger |
|---|---|---|---|
| C-001 | PR #2 pinned head 5c75413ce8f40073cf4951ae3dec48ec89d16db7, finite held [1,15]×10⁻⁶: D2 number−; D4/D8 three admitted moments+ | SUPPORTED_WITH_SCOPE (receipt arithmetic only) | [DM-AUDIT-001](../findings/DM-AUDIT-001/REPORT.md); re-open on changed input or raw-node mismatch. No physical convergence or independent reviewer certification. |
| C-002 | PR #2 pinned head, finite held [3,15]×10⁻⁶, three adjacent blocks, D2 number−; D4/D8 three admitted moments+ | SUPPORTED_WITH_SCOPE (receipt arithmetic only) | [DM-AUDIT-002](../findings/DM-AUDIT-002/REPORT.md); verify raw nodes and independent review. |

| C-003 | PR #2 pinned head, D8 exact final-gap [1e-5,1.0689130895889085e-5] | SUPPORTED_WITH_SCOPE (stored angular nodes, frozen aggregate and provenance) | [DM-AUDIT-003](../findings/DM-AUDIT-003/REPORT.md); 96/96 digests, raw and weighted sums to roundoff, positive three held net signs; no fresh angular recomputation or independent approval. Reopen on source/receipt changes. |
