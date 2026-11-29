# Defect register

| ID | Source | Severity | Status | Evidence / correction |
|---|---|---|---|---|
| D-001 | PR #2 head 5c75413ce8f40073cf4951ae3dec48ec89d16db7, upper-union reducer omits index-2 hash validation; C-001 upstream dependency | P1 provenance | FIXED_PENDING_CHECK | [Reproduction and exact hashes](../findings/DM-AUDIT-001/REPORT.md); [draft correction PR #4](https://github.com/knowledgemystery-ai/Dark-Matter/pull/4); 3 local tests OK, all four historical upper input hashes and seven sums confirmed by alternate arithmetic; final-gap stored-node provenance and aggregate replay completed (DM-AUDIT-003); independent review and fresh angular recomputation pending. No corruption of actual data demonstrated. |

| D-002 | PR #1 head 90c141722376dab64e4cd10422d545474817787c, BEST comparator evaluate_records; C-004 | P1 diagnostic gate | FIXED_PENDING_CHECK | [DM-AUDIT-004](../findings/DM-AUDIT-004/REPORT.md); original accepts two duplicate diagonal pairs and four nonrectangular settings, patched gate rejects both, eight isolated aggregation cases pass. [Draft PR #27](https://github.com/IskanderAbdullin/Dark-Matter/pull/27); full tests and independent review pending. Actual historical 2x2 unchanged. |
