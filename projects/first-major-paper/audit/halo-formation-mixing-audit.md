# Cross-PR audit: collisionless halo formation and phase-space mixing

Round 004, 2026-11-29. Existing evidence replay and reversible analysis only. Not a new selected-paper experiment, no physical evolution or independent reviewer PASS.

## 1. One necessary condition, different input hypotheses

The primary [Dehnen 2005 text](https://arxiv.org/pdf/astro-ph/0504246), sec. 2.4 (p. 4, eqs. 23–27), was inspected directly including the theorem page. It uses convex excess-mass functionals to characterize mixing; arbitrary changes of coarse-graining do not automatically satisfy a monotone time law. For a fixed fine-grained initial population, volume-preserving transport followed by mass-preserving local convex averaging cannot increase D(F)=int (f-F)_+ dGamma. A subpopulation after escape contributes no more than the full final excess, by monotonicity. This is a necessary test, not constructive existence of a gravitational trajectory. Use a common canonical phase measure and physical occupation for the same species. [Madsen 1990](https://doi.org/10.1103/PhysRevLett.64.2744) already applies phase-space bounds to bosonic DM; its abstract accessed, full argument not checked. No novelty claimed for the general mixing condition.

PR1 [paper 03](https://github.com/IskanderAbdullin/Dark-Matter/blob/90c141722376dab64e4cd10422d545474817787c/continuation-04/papers/03-six-dimensional-casimir-tail.md), [paper 10](https://github.com/IskanderAbdullin/Dark-Matter/blob/90c141722376dab64e4cd10422d545474817787c/continuation-04/papers/10-casimir-mixing-constraints.md) compare a homogeneous relativistic thermal zero-mu Bose relic (unbounded f at zero momentum, positive infinite momentum tail) to an exactly critical finite linear-lowered halo. Both have high-F superlevel volume ~F^-3; matching only the exponent is insufficient. The cubic central potential correction gives the positive next term ~F^-7/2, so equality of every level volume cannot follow from a leading normalization match. The high-F necessary excess margin s=4 Ic Q/(sqrt(pi) 3 sqrt(3) zeta(3) sqrt(pi/2)) is conditional on equal total number. Equality s=1 also fails the next-order term; source root eta~1.35167 is not a physical tidal cutoff bound.

PR2 [finite lowered subcritical halos](https://github.com/knowledgemystery-ai/Dark-Matter/blob/5c75413ce8f40073cf4951ae3dec48ec89d16db7/kinetics/INDEPENDENT-HALO-BOSE-FINITE-LOWERED-MIXING-2026-11-26.md) instead use a bounded, finite homogeneous patch with a near-packed logistic initial momentum shape, whose maximum matches the final bounded halo cap. The logistic tail is not compact support. This is a different comparison than PR1, not a contradiction. Both share the low-F support result below.

## 2. General low-occupation obstruction

Let M_i=M_h=N>0 with finite N, V_h=measure{f_h>0}<infinity, V_i(F)=measure{f_i>F}->infinity as F decreases to zero. Then exactly

    N-D_h(F)=int min(f_h,F) <= F V_h,
    N-D_i(F)=int min(f_i,F) >= F V_i(F).

Thus D_h(F)>D_i(F) at sufficiently small F. The proof does not require thermal BE, an unbounded maximum, any specific mass, or a discontinuous energy cutoff; it only needs the stated support and count hypotheses. The result agrees with the PR1 and PR2 arguments; do not present it as a new general mixing theorem. The inequality fails to compel a positive *observable* mass loss: as F->0 both deficits tend to zero. A noncompact halo envelope, a different initial tail, selective escape, changed species count or collisions change the premises. For an open patch the necessary bound is N_h/N_i <= inf_F (D_i/N_i)/(D_h/N_h), where denominators are nonzero. Sampled thresholds give upper bounds on retention, not the exact infimum.

## 3. PR1 direct occupation integral replay

Re-solved five critical linear-lowered cases eta=.5,1,2,4,6 with two radial RK4 steps and momentum quadrature orders. Directly integrated (f-F)_+ and min(f,F), independently of original level-volume quadrature. Consistent integrated total count; positive small-F difference from deficits, not subtracting two nearly equal total counts. [Code](checks/mixing-excess-mass-replay.cjs), [receipt](checks/mixing-excess-mass-replay.json).

| eta | leading high-F margin | D_h/D_i at F=.001 | D_h/D_i at F=1 |
|---:|---:|---:|---:|
| 0.5 | 0.1387877 | 1.07505385 | 6.55277020 |
| 1 | 0.5512946 | 1.07206714 | 2.71010778 |
| 2 | 2.1532981 | 1.06372116 | 0.86674864 |
| 4 | 8.2612697 | 1.01581428 | 0.23061796 |
| 6 | 20.0005810 | 0.81473723 | 0.09376328 |

12 archived rounded entries compared; maximum absolute difference 3.1129e-4 (eta=1,F=100). For eta=4,F=1e-8, original 1.0000090765, direct deficit replay 1.00000962177, difference 5.45e-7 in ratio or roughly 6% of tiny excess above unity. Both violate the necessary mixing condition. The replay is not exact reproduction to all quoted digits; no rigorous discretization enclosure. At eta=6,F=.001 no sampled violation but F=1e-8 gives ratio 1.00000643923, consistent with the general support proof. All higher-F numbers must be read within numerical resolution. No claim of a real galaxy losing a specified fraction of mass. Code executed in JS runtime; standalone Node wrapper not separately invoked.

## 4. PR2 normalization defect and direct deficit replay

In the pinned [finite lowered code](https://github.com/knowledgemystery-ai/Dark-Matter/blob/5c75413ce8f40073cf4951ae3dec48ec89d16db7/kinetics/halo_bose_finite_lowered_mixing_reference.py) the halo excess is divided by ODE count norm, while full integrated quadrature count chk can differ by up to ~1.13e-5 relatively. The archived JSON stores the absolute closure defect. At tau=F*/cap=1e-10, **all four** reported 1-D_h/N exceed the analytic upper bound F* V_h/N. In the F=.512,W=5 control, reported deficit 5.07038869e-7 versus upper 1.86246315e-8 (factor 27.22); excess is almost exactly the archived closure defect 4.88414238e-7. This is a numerical consistency issue, not a failed physical mixing criterion. [Algebraic audit](checks/pr2-mixing-normalization-audit.json). The signed closure defect was not recorded, so sign inferred from the necessary interval is not asserted as archived measurement.

Independent log-radius RK4, two quadrature tiers, same cap-matched lowered ansatz and logistic comparator, integrates the **positive min(f,F*) deficit** on split radial/momentum domains and normalizes by integrated count in the same measure. Every 56 sampled halo deficit satisfies the exact upper bound; 4 models x 7 thresholds x 2 tiers. At the finest tier:

| cap | W | old deficit at tau=1e-10 | new direct deficit | corrected necessary retention ratio |
|---:|---:|---:|---:|---:|
| 0.512 | 5 | 5.0703887e-7 | 1.8624641e-8 | 1.00000001774 |
| 7000 | 2 | 1.0575369e-5 | 9.2245352e-6 | 1.00000922374 |
| 7000 | 5 | 1.0489102e-4 | 1.0178510e-4 | 1.00010179458 |
| 7000 | 8 | 2.4632074e-3 | 2.4519789e-3 | 1.00245800501 |

All archived sampled threshold decisions are unchanged in this independent approximate replay (ratios >=1). For .512,W5 corrected margin above 1 is ~28.5x smaller than old reported margin. The finite-volume sufficient log-threshold estimates agree to within .039 in log-level on the four cases; these can be extremely tiny and do not quantify an observable deficit. The analytic low-F obstruction is intact. Some old full-volume numeric digits near D/N=1 are not justified by the ODE/quadrature normalization closure. Use direct deficit and common normalization for future threshold-sensitive claims. [Code](checks/pr2-finite-mixing-direct-deficit.cjs), [receipt](checks/pr2-finite-mixing-direct-deficit.json). This is a separate audit proposal inside Paper I; PR2 source untouched, no accepted source correction or independent reviewer. Inform subsequent scientific review via ledger, not a duplicate PR against another workstream.

## 5. High occupation: capped, clipped and shifted are distinct

[PR2 high occupation](https://github.com/knowledgemystery-ai/Dark-Matter/blob/5c75413ce8f40073cf4951ae3dec48ec89d16db7/kinetics/INDEPENDENT-HALO-BOSE-HIGH-OCCUPATION-MIXING-2026-11-26.md) correctly distinguishes plateau vs nonplateau. If both occupations have maximum F, D(F-eps)/eps -> measure{f=F} by dominated convergence for finite count and cap>0. A clipped core has positive plateau volume, whereas a smooth strictly decreasing initial momentum shape in a finite patch has none. It cannot attain that same cap on a plateau by the specified mixing. No obstruction of this specific form for an initial waterbag, a smaller final cap, or an appropriately rounded profile. The smooth shifted core has D~eps^4 since its near-max region is six-dimensional quadratic; uniform progenitor 1-f/F~Cu^n has D~eps^(1+3/n). For n<1 the progenitor cannot match even the shifted core at equal cap for a finite patch; n=1 compare coefficients, n>1 leading comparison alone inconclusive. These elementary asymptotics are conditional, not proof of formation from a real source. Read stored high-level receipts and implementation, no independent re-integration of that local comparator this round. Extreme near-max thresholds are not observational claims.

[PR2 cap-core](https://github.com/knowledgemystery-ai/Dark-Matter/blob/5c75413ce8f40073cf4951ae3dec48ec89d16db7/kinetics/INDEPENDENT-HALO-BOSE-PRIMORDIAL-CAP-CORE-2026-11-26.md) proves quadratic smoothing for its clipped ansatz. [Finite-cap bound](finite-cap-central-bound.md) generalizes the local response check within bounded isotropic stationary energy DFs (including nonmonotone bounded energy functions), using a moment rearrangement at fixed local density. This links the finite-cap assumption to the loss of an exact critical linear cusp without selecting a particular clipped DF. It is preliminary algebraic synthesis, not a validated physical primordial cap.

## 6. Cosmological crosswalk and actual missing bridge

[PR2 geometric phase capacity](https://github.com/knowledgemystery-ai/Dark-Matter/blob/5c75413ce8f40073cf4951ae3dec48ec89d16db7/kinetics/INDEPENDENT-SCALAR-COLD-OCCUPATION-PHASE-CAPACITY-2026-11-26.md) uses a filled ball at cap F as a cost minimizer at fixed number, by elementary rearrangement, and reports minimum ballistic path targets in a fixed background. The required cap 1.97e5 for half of .120 at <=.1 Mpc is a **conditional design target**; no physical source produces it here. [Native near-packed CLASS inputs](https://github.com/knowledgemystery-ai/Dark-Matter/blob/5c75413ce8f40073cf4951ae3dec48ec89d16db7/kinetics/INDEPENDENT-SCALAR-COLD-PACKING-NATIVE-CLASS-2026-11-26.md) compare two imposed scalar profiles, density .060 plus imposed CDM .060, against .120 CDM. At z=5 k=5 h/Mpc, dense reported ratios .09922 (F=1), .99484 (F=200000), with joint tier drift .763% and .0126%. Read report and exact stored power table; no new solver or actual production spectrum. No proof the ballistic minimizer also maximizes transfer, no observational likelihood, and no justification to use either imposed cap as a measured or produced halo occupation. Do not combine the closed thermal relic patch proof with bounded counterfactual CLASS spectrum as though they were the same initial model. A coherent follow-up could connect supported conditional halo formation constraints with a specified kinetic source, but needs an actual matched species/count/occupation history, nonzero tail/error bounds, and novelty against previous phase-space literature. No topic selection.

