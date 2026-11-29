# Original idea — primary-text crosswalk and novelty constraints (2026-11-29)

Primary publication: I. G. Abdullin and V. A. Popov, JCAP 11 (2021) 055, [DOI](https://doi.org/10.1088/1475-7516/2021/11/055), [arXiv:2107.06237v2](https://arxiv.org/pdf/2107.06237v2). Full 31-page arXiv preprint was accessed; relevant pages and equations, rotation-curve tables and figures were checked visually. This supersedes the initial abstract-only access limitation. Equation/table crosswalk is not a validation of the underlying physical assumptions or fits.

| ID | Primary-text claim or construction | Follow-up / boundary |
|---|---|---|
| O1 | Sec. III A, eqs. (22)–(34): local nonrelativistic Bose equilibrium in Thomas–Fermi approximation with mean field 2gn, subsequently neglected. Eq. (28) contains the multiplier 1 + [2g/(lambda_dB^3 kT)] Li_1/2(z). Eq. (29) is the ideal limit. Fig. 2 already shows minimum core radius at the critical limit. | Neglect of g is nonuniform near z=1; distinguish the ideal limit from the HF model. Minimum core radius is already published. Finite-mass truncation, stability, kinetic admissibility and escape are distinct questions. |
| O2 | Sec. III B, eqs. (36)–(41): smooth isothermal condensate-star population via Jeans equilibrium, with central density ratio alpha and dispersion ratio gamma=V0^2/v^2. | Equality alpha=gamma used in the fitting construction is an assumption, not an identity. Static profile is not proof of formation, survival, heating or feedback. |
| O3 | Sec. IV, eqs. (50)–(53), Table I and fit figures: 22 LSB galaxies, DM-only model; individual inferred masses span approximately 29–152 eV for the cases with determined mass, three classical-limit nu=0 cases do not determine m. Shared 86 eV fit uses 20 after excluding F571-8 and UGC-11648. Two-component fit improves the two outliers' reported scores (3.01 to 0.92 and 6.43 to 0.46) with an extra parameter. | The 86 eV is conditional on sample, selection, fitting assumptions, degeneracy and omitted baryons. Require actual data, likelihood/uncertainties, comparable parameter counts, nuisance modeling and alternative profiles. No new observational likelihood calculated here. |
| O4 | Sec. III C, eqs. (43)–(46): abundance argument assumes relativistically decoupled equilibrium and a condensate number enhancement proportional to (Tc/Td)^3. | Neither decoupling equilibrium nor primordial condensate formation follows from that expression. Production/entropy/transfer and halo relaxation must be checked separately; do not equate thermal benchmark to a specific portal history. |

## Directly relevant priority constraints

- 2019 related work: [journal record](https://stfi.ru/ru/issues/2019/01/STFI_2019_01_Abdullin.html), [abstract mirror](https://sciup.org/galo-boze-kondensata-temnoj-materii-s-nevyrozhdennoj-komponentoj-142221693), [DOI](https://doi.org/10.17238/issn2226-8812.2019.1.26-44). The abstract describes compact condensate droplets and mixed condensate/noncondensate structure; original full PDF retrieval failed (502). Do not assert complete equation comparison.
- 2025 related work: [article mirror](https://sciup.org/galakticheskoe-galo-temnoj-materii-iz-legkih-bozonov-142244062), [DOI](https://doi.org/10.17238/issn2226-8812.2025.1.7-11). Minimum noncondensed core radius and compact-object scenario already present; original journal PDF failed (502); mirror text read, formula rendering imperfect. The minimum radius was also in 2021, so cannot be a standalone new claim.
- Kirejczyk, Müller and Chavanis, Phys. Rev. E 105, 034145 (2022), [DOI](https://doi.org/10.1103/PhysRevE.105.034145), [arXiv:2110.01049v2](https://arxiv.org/pdf/2110.01049v2), Appendix B, eqs. (B1a), (B8), (B10). Direct comparison establishes that the ideal local critical density cusp and first two coefficients are **already present** in the earlier work; see below.
- Slepian and Goodman, MNRAS (2012), [DOI](https://doi.org/10.1111/j.1365-2966.2012.21901.x), is adverse literature on thermally equilibrated repulsive bosonic DM with a condensed core/envelope. Do not automatically apply its constraints to a different population of compact objects; full assumption crosswalk still required.
- Existing repo [related-publication crosswalk](https://github.com/IskanderAbdullin/Dark-Matter/blob/f77e75a43e99f03c5ae4dc1d732731bbb9ba3fca/continuation-02/08-related-primary-publications.md) remains useful but the original 2021 full text and exact 2022 local matching now supersede the initial novelty assessment.

### Exact local comparison: ideal critical expansion

With Z = zeta(3/2), use the prior work's critical potential equation (B1a), u'' + (2/rhat)u' = 6 sqrt(That_c) Li_3/2(exp(-u)). Change radius to xi = sqrt(6 sqrt(That_c) Z) rhat and set x = rho/rho(0). This gives y'' + 2 y'/xi = Li_3/2(exp(-y))/Z, precisely the normalized ideal critical central ODE of the repository. In the same normalization, (B8), (B10) yield

    x = 1 - A xi + C2 xi^2 + O(xi^3)
    A = 2 sqrt(pi)/(sqrt(6) Z) = 0.5539795457971796
    C2 = pi/(6 Z^2) - zeta(1/2)/(6 Z) = 0.16989234166808603.

See [arithmetic receipt](checks/critical-prior-art-coefficients.json). Independently, the polylog expansion and the regular central Poisson solution y=xi^2/6 - A xi^3/12 + ... give these coefficients. Outer boundary choices do not change this local coefficient comparison; they can change global equilibria, stability and ensemble questions. This is a priority correction, not a claim that every repo result is old or that prior work covered the same global model.

The repository's [draft critical-core paper](https://github.com/IskanderAbdullin/Dark-Matter/blob/f77e75a43e99f03c5ae4dc1d732731bbb9ba3fca/papers/01-critical-core-asymptotics.md) cannot claim standalone novelty for the ideal cusp or these two coefficients. [HF regularization](https://github.com/IskanderAbdullin/Dark-Matter/blob/f77e75a43e99f03c5ae4dc1d732731bbb9ba3fca/continuation-02/06-critical-mean-field-regularization.md) instead concerns positive b=2gn0/(kT), central analytic rounding x=1-xi^2/(6b)+..., and a crossover scale O(b); this is a possible distinct direction but not yet novelty-checked, and its domain/physical relevance and other regularizations must be assessed.

Candidate A must exclude already-published ideal-cusp and minimum-radius claims as independent contributions. E may test exact mathematical/numerical limitations; B tests O4; C tests O3; D tests O2. No candidate ranked or selected; all-PR and independent review gates remain open.

## Round 006 primary-text access update

Both 2019 and 2025 original journal PDFs now accessible as extracted full text, superseding the earlier retrieval failures above. [Equation and priority crosswalk](published-2019-2025-crosswalk.md). Page screenshots timed out; visual verification and further adverse literature remain pending. No candidate selection.

## Round 007 priority update

[Adverse and competing literature](prior-art-crosswalk-007.md): Yin (2023) already covers relativistic decay Bose ignition/burst, number-difference invariance and degeneracy cooling; finite-mass rest-band bounds are different regimes. Slepian–Goodman (2012) constrains its repulsion-supported condensed core and envelope, not automatically the original thermal noncondensed core. [Closure audit](kinetic-closure-failure-crosswalk.md) and [IR bound](thermal-ir-critical-audit.md) are preliminary scoped arguments, not novelty certifications. No final topic lock.
