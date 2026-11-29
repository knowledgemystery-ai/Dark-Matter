# Research specification r0.1 — full-corpus audit and Paper I selection

**Status:** proposed methodology; preliminary self-check only. Independent review and agreement on the scientific uncertainty profile remain pending before the selected paper's main experiments. Source collection, inventory and reversible preliminary screening may begin.

## 1. Questions
What did the original model assert? Which scientifically distinct extensions have been developed, corrected or invalidated? Which set forms a genuinely new, coherent, technically defendable major paper? Which results are missing for that paper, and what would falsify its claims?

## 2. Scope and baseline
All Dark-Matter research, not just main or the five early manuscripts. Start from the pinned source snapshot; enumerate current refs, PRs (including nonmerged heads and any accessible closed PRs), relevant historical commits and archived research. Use existing catalogs, reports and CI evidence first. Track unavailable original inputs, workflows and expired artifacts explicitly; do not infer success from their names. Audit public scientific sources only. No modification to ongoing research branches.

## 3. Inventory and evidence method
For each source record retain path, ref/commit, blob SHA (or run/artifact ID), type, scientific domain, summary, related claim IDs, processing status and whether superseded. Every unique relevant blob receives a classification; identical blob copies need one substantive review with all origins, while changed versions must be compared. Distinguish scientific sources from repeated outputs, generated files and administrative material. Coverage report counts total, unique, reviewed, classified duplicates, excluded with reason, inaccessible and unresolved. Audit substantive claims rather than mechanically reading redundant raw outputs; review representative outputs plus all claim-bearing outputs and exceptions. Preserve mapping to every source, including excluded items.
Claim ledger fields: claim ID; exact proposition and domain; assumptions; derivation/data; code and numerical configuration; input/output immutable links; independent checks; status (supported within assumptions / conditional / exploratory / disputed / superseded / failed / not checked); uncertainty, limitations, dependencies and required action. For conflicting results identify the operative correction and preserve invalid evidence.
Cross-check original source with reported 2019 and 2025 publications and close literature; verify bibliographic identifiers and full relevant arguments from primary sources, not titles or abstract alone. Record search date, queries and unresolved access. Use existing bibliography as index, not proof of novelty.

## 4. Selection methodology
Generate 3–6 coherent candidate manuscripts (not just labels); each contains one central question, provisional central claim, supporting results, counterevidence, prior art, gaps, figures and bounded verification plan. Reassess after coverage. Compare with independent reviewer input; record explicit reasons for rejecting/deferment.

Hard gates (cannot compensate by scores):
1. Direct substantive extension of the original model, distinct from already published results.
2. Defensible novelty relative to closely related literature, or well-defined original constraint/negative result.
3. Central claim can be mathematically or empirically tested and evidence obtained with available data/resources; no dependence on a speculative missing bridge essential to the claimed conclusion.
4. Reproducible, internally consistent support with honest limitations; unresolved critical contradictions prevent readiness.
5. Sufficient coherence and substance for one major research article (not a broad unverified theory or an isolated trivial correction).
Candidate may be 'promising but not ready' until its bounded gap closure is performed.

Score remaining candidates 0–5 with evidence, uncertainty and reviewer objections: direct relevance 20%, novelty 25%, evidence readiness 25%, scientific importance/falsifiability 15%, feasible gap closure 10%, narrative coherence 5%. These weights are provisional decision aids, not probabilities. Compare ranking sensitivity (change plausible weights, mark tied or unknown criteria); never score inaccessible evidence as confirmed. If no hard-gate candidate is ready, prioritize discriminating tests and revisit the selection; no forced positive outcome.

## 5. Paper-specific research gate
Before main new experiments, freeze a reviewed protocol: hypotheses (including adverse alternatives), exact mathematical regime/units/normalizations and parameter ranges, baselines, datasets, estimands, convergence and conservation checks, uncertainties, negative controls, stopping criteria, expected evidence and what would change the conclusion. Do not retrospectively tune success thresholds to the observed outcome. Separate explorations from confirmation. Preserve scripts, dependencies, exact revisions, seed/grid/time settings, failed runs, numerical tables and figure source. A rigorous local no-go result is publishable only in its proven class. Distinguish static equilibrium, collisionless stability, collisional relaxation, cosmological viability and observational inference.

Independent reviewer must check protocol for scientific relevance, applicability, feasibility, prior-art coverage, acceptance and falsification. Review status starts NOT_REVIEWED; no implicit PASS. The audit may be refined while the review is pending. Scientific result review is separate.

## 6. Manuscript standards
English from first draft; consistent notation, definitions, dimensions and explicit uncertainty. Full paper centered on one contribution: Introduction (original idea, prior art, unresolved problem); model and assumptions; methods; results (analytic and numerical as warranted); discussion, limits and predictions; conclusion; appendices/supplement; reproducibility statement. Each quantitative claim and figure has evidence provenance. Independently verify references, calculations, figures and manuscript PDF. No invented values, fake fits, unjustified priority, or universal particle-mass claims. Do not equate conditional CLASS runs or toy transport with observation. Explicitly describe known negative tests relevant to conclusions; do not suppress counterevidence.
Choose venue only after result scope and quality are known, check current author instructions. No external submission or authorship decision without owner.

## 7. Initial self-check
Goal, evidence inventory, coverage, selection, independent checks and final deliverables are linked. Major uncertainty: actual scientific validity of branch-specific results and novelty are not yet determined; no topic choice or conclusion is authorized by preliminary screening. Initial risk profile: NOT_AGREED; intended standard is submission-quality, cautious conditional claims, no unsupported inference. This is a working proposal; resolve risk/uncertainty expectations before finalizing methodology. Phase 0 source inventory is permitted and reversible.
