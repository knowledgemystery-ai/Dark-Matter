# Round 018 — UGC-5750 source recovery and independent Bose-halo replay

2026-11-29. Resume PR3 head 1bb268c3feb4abdb6924290a6e16471413ebba1f; no topic selection or method acceptance. Parallel CLASS audit PR29/30 already addresses archived raw replay, so prioritize unresolved original-observation provenance instead of duplicating it.

## Primary sources and discriminating controls

- [Original paper](https://arxiv.org/pdf/2107.06237), Table I, Fig. 3 UGC-5750 panel, Eqs. 29, 32, 50–53.
- [DensePak release](https://astroweb.case.edu/ssm/data/KuzioDpak0608.dat), 10 UGC-5750 radial velocity rows, and [smoothed H-alpha–HI release](https://astroweb.case.edu/ssm/data/RCsmooth.0701.dat), 11 rows. Both directly displayed and transcribed into replay.py, not byte-hashed original files. [Data index](https://astroweb.case.edu/ssm/data/index.html).
- At adopted D=56 Mpc the 10 DensePak radii and velocities match the figure visually; the 11-point smooth release fails the comparison. The distance is consistent with the literature (https://doi.org/10.1093/mnras/stv1504). This is strong inferred source identity, not recovery of the authors' historical input file. No claim about the original authors' exact provenance or intent.

## Independent comparator fits

Diagonal weighted velocity residuals, two fitted shape parameters (analytic least-squares velocity amplitude for fixed R); radius scan log R [-12,18] with .05/.025 spacing, bounded local refinement; stable small-x expansions. IS via log-radius Lane–Emden with relative tolerances 1e-9/1e-11. DensePak/old smooth comparison, reduced chi-square:

| Model | Published | DensePak | Smooth |
|---|---:|---:|---:|
| PIS | 1.25 | 1.2525120736 | .1556419063 |
| IS | 1.26 | 1.2561726583 | .0311309586 |
| Burkert | 1.24 | 1.2380637883 | .0786231429 |
| NFW | 2.21 | 2.0944410341 (limit) | 1.2479038529 |

Maximum absolute chi-square difference across two calculation levels 1.52e-9. Initial boundary assertion identified NFW at the upper scan edge; rather than conceal it, evaluated analytic R-to-infinity profile V=B sqrt(r), chi-square 16.7555282725, B=10.0131020069 in angular coordinates. This feasible limiting score is below printed NFW 2.21; original finite radius bounds/numerics unknown. No proof of global optimum and no accusation of an original error. The other three DensePak scores round to Table I. The old PIS coverage increases from 19/22 to 20/22 using the mixed releases. UGC-11583 and ESO-3020120 last-digit mismatches remain.

## Original noncondensed Bose model

Independent potential formulation: eta=-log(z_c), nu=Li_(3/2)(exp(-eta)); with x=xi, psi gravitational potential in thermal units, u=x*dpsi/dx, dpsi/dlog(x)=u, du/dlog(x)=x^2*Li_(3/2)(exp(-eta-psi))/nu-u. Circular speed V0*sqrt(u); m^4=sqrt(pi/2)*hbar^3/(G*nu*R^2*V0). Use regular small-x initialization. Polylog via 18-term convergent expansion below t=1 and 50-term positive sum above, PCHIP log density on sqrt(t). 12 selected direct polylog checks per resolution, max relative discrepancy 7.05e-12 and 7.72e-13, not a uniform error bound. Two grid sizes 8193/16385, solver rtol 1e-9/1e-11. Fixed critical nu=zeta(3/2) and fixed rounded nu=2.61 are separate controls, not proof of free-nu global optimum. Fixed 86 eV uses mass relation and two-dimensional bounded optimization with five starts, all converged.

Fine critical: nu=2.612375348685488, R=3.5045278785 kpc, V0=73.7850544741 km/s, m=31.3624989411 eV, chi-square=9.8443212617. Dividing by 8 gives 1.2305401577, by 7 gives 1.4063316088. Printed R=3.5, V0=73.8, nu=2.61, m=31, reduced=1.23. Thus printed score is consistent with N-2 at the critical boundary, not N-3; no boundary likelihood calibration implied. Rounded-nu replay gives 1.2305424872. Fixed 86 eV: nu=.1073879019, R=2.7552074252 kpc, V0=51.3627056796 km/s, chi-square=10.0468955176, reduced=1.2558619397 (printed 1.26). Two-level absolute score changes 2.19e-9 critical and 1.27e-10 fixed-mass. Difference between these raw chi-square scores ~.203 is small; no universal mass inference, new physical result or confidence interval follows. D fixed; no baryonic/nuisance likelihood. Do not generalize to other galaxies.

## Aggregate consequence

Round017 conditional retained N=233 and 193 local degrees of freedom assumed a dropped smooth point for UGC-5750; better supported interpretation is ten DensePak points instead of eleven smooth points. Rounded pooled 86-eV=.2668912, IS=.3198549; with one additional global mass parameter, conditional 86-eV=.2682813. This remains conditional on other memberships and printed values, not exact historical Fig. 4 reconstruction. No complete 20-galaxy Bose refit.

## Parallel PR reconciliation

- [PR29](https://github.com/IskanderAbdullin/Dark-Matter/pull/29): actual two-file patch, empty merged discussion, omitted eighth Newtonian uniform-cold negative-control summary; max longwave deviation 22.0604480767 from ratio 23.0604480767. Not a new physical result.
- [PR30](https://github.com/IskanderAbdullin/Dark-Matter/pull/30): actual report/replay and eight-file patch, empty discussion; parallel DM-AUDIT-006 reports four archived ZIPs, 72 power ratios, 12 cell moments, 24 component errors, 16 partition and six hierarchy summaries. Overlaps prior Paper I round007; do not double-count or claim an independent rerun.
- [PR31](https://github.com/IskanderAbdullin/Dark-Matter/pull/31): actual two-file patch, empty discussion; finite strictly increasing represented total-energy guard for interpolation/projection plus query-energy finite guard. Strict momentum order alone does not guarantee distinct represented total energies. New regression suite not rerun here, no independent acceptance.
- Full delta trees/history/reviews and major PR1/2 coverage remain partial.

## Reproduction and limits

Run from checks/ugc5750-018: python replay.py and python bose.py with numpy, scipy, mpmath. Executed in cloud; compact selected actual outputs saved in receipt.json. Raw displayed rows retained in scripts. Original byte-level file, original fit configuration, NFW finite bounds and other galaxies' exact inputs are still missing. No independent reviewer PASS, manuscript, final topic, merge or handoff. Next: complete original multi-galaxy source crosswalk/replay and PR1/2 continuum/chemical and delta tree evidence; reconcile new PRs before decision.
