# Observational audit — original 22 LSB galaxies and SPARC pilot

Round 005, 2026-11-29. Reversible source/evidence checks; no selected-paper main experiment or independent reviewer. Keep all datasets and inference objectives distinct.

## 1. Original 2021 paper and actual source data

[Abdullin & Popov (2021), JCAP 11 055](https://doi.org/10.1088/1475-7516/2021/11/055), [arXiv:2107.06237v2](https://arxiv.org/pdf/2107.06237). PDF accessible at unversioned PDF endpoint (document identifies itself as v2, 7 Nov 2021); versioned PDF path failed in this round. Rechecked Sec IV pp18–25, Table I and Fig4/Table II visually, eqs 50–53. 22 selected LSB systems, baryonic gravity deliberately neglected, 3 independent free halo/particle parameters, 2 at fixed m; ordinary diagonal residual sum Eq52 and per-galaxy reduced scores. Twelve reported rounded nu=2.61, another 2.6, 3 nu=0 with indeterminate mass. The common 86 eV result excludes F571-8 and UGC-11648 after seeing poor fits. Neither 20 galaxies nor 86 eV is an unbiased population inference.

[Original H-alpha data release](https://astroweb.case.edu/ssm/data/RCHalpha.0701.dat), linked by [original investigator's data page](https://astroweb.case.edu/ssm/data/index.html), 547 text lines observed, signed radii in arcsec and inclination-corrected signed velocities. [Different smoothed hybrid H-alpha/HI file](https://astroweb.case.edu/ssm/data/RCsmooth.0701.dat) has 395 lines. [McGaugh, Rubin & de Blok 2001](https://arxiv.org/abs/astro-ph/0107326) is the original long-slit data article. Raw F583-4 group has 19 observations including origin vs 12 SPARC points; the two cannot be treated as identical. Original fit needs precise original adopted distances, orientation/folding, errors, point selection, nuisance conventions, Eq52 minimizer and full unrounded per-galaxy objective. Located actual primary data but not downloaded all bytes or fitted original 22.

[Table I arithmetic](checks/original-table1-arithmetic.json) unweighted means of published rounded per-galaxy reduced scores: all22 free Bose .41577, fixed86 .69527, IS .76709, PIS .41427, Burkert .60732, NFW .97727; retained20 .19285, .2928, .3468, .1892, .28355, .9515 respectively. These are NOT summed ordinary chi-square or likelihood comparisons, and degrees-of-freedom differ. PIS slightly lower than free Bose even in these particular unweighted means. Fig4 visually near .265 minimum, IS dashed ~.32, not equal to the direct means .2928/.3468. Exact aggregation formula/weights and unrounded data not recovered; record a reproduction question, not a confirmed error. The Table I mass values reconstructed from rounded R,V0,nu differ by a few percent in some cases, consistent with limited tabular precision, not evidence of formula error. Only eight matches by simple catalog-name rules among original 22; three exact F-series names (F563-1,F568-3,F583-1) in selected SPARC pilot. Not an exhaustive astronomical alias verification.

## 2. Actual SPARC mirror and exact archived experiment replay

[SPARC official Table 2](https://astroweb.cwru.edu/SPARC/MassModels_Lelli2016c.mrt) and [Table 1](https://astroweb.cwru.edu/SPARC/SPARC_Lelli2016c.mrt) read at official origin; table headers, counts by lines and all 12 F583-4 rows checked against PR2 extract and mirror. Source master paper [Lelli et al. 2016](https://arxiv.org/abs/1606.09251). Entire mirror data bytes retrieved by pinned Git blob from LoaneShark/gravity-sandbox: mass models 3f0ea8e3577ec9e0226e4f6a65f1019d45f1aec6, metadata 8cdfb503c58bf5f4fc6321e976f7caec6e353bf3. No bytewise official-origin hash comparison yet. Cite original data creators. Independent parsing confirms 175 galaxies,3391 points,361 negative signed gas entries,214 negative nominal halo residuals at fixed .5/.7 M/L; Q1/Q2/Q3=99/64/12,12 inclinations below 30,153 pass Q<=2 and i>=30. No negative nominal residual is itself a negative physical halo density measurement.

Executed the exact [archived Node pilot code](https://github.com/IskanderAbdullin/Dark-Matter/blob/f77e75a43e99f03c5ae4dc1d732731bbb9ba3fca/continuation-02/code/sparc_pilot_compare.js) (blob 1b42b89e6c0456259bf30d1739db79da205eff75) with only an in-memory text I/O wrapper in isolated JS runtime. No optimizer, ODE, grid, selection or score changes. All six archived train/holdout aggregate values, counts, selected names and wins match exactly; full per-galaxy fit parameters and scores now archived, which the earlier aggregate receipt did not retain. This is an actual replay, not just a report read. [Receipt](checks/sparc-pilot-exact-replay.json).

| Model | Original 353 train pts | Original 131 heldout pts | Wins |
|---|---:|---:|---:|
| Fixed m86 ideal Bose | 1749.950152 | 616.826286 | 5 |
| Burkert | 961.837786 | 411.520747 | 4 |
| PIS | 550.787738 | 252.948824 | 11 |

The old data/SPARC-DATA.md says no fit exists; superseded by later note13 and appendix Paper04, now exact replay. Starter Python likelihood is still unfitted; do not equate starter code with pilot. Removing F563-1 (i25) without refitting reproduces all rounded note15 subtotals. Two fixed86 pilot fits lie within .01% of critical nu (NGC3741,UGC01281); the latter has large residual. Original use of an upper median rather than midpoint median in even-size groups did not change the chosen 20 in this dataset. No changed source code.

## 3. Selection leakage and influence: negative evidence for a naive general conclusion

The original eligibility computes the nominal DM fraction and positivity on ALL observations including heldout velocities, so the radial holdout was conditional on them. One galaxy (UGC01281) accounts for 288.2582 of the signed total difference 363.8775 in holdout chi-square Bose minus PIS, **79.22%**. It has i90deg, Q1, fitted near critical. Subtracting it alone (not a new fit) leaves Bose300.0275, Burkert368.8126, PIS224.4083: PIS still best, but Bose/Burkert ranking reverses.

Apply the same eligibility criteria only to training velocities, while using the original total radius-count cut and radial split. D631-7 becomes eligible (negative nominal residual -49.732 on a heldout row, min train +13.885); alphabetic first-20 order pushes out UGC01281, which is itself still eligible. Fit only the newly included galaxy with the exact pinned original optimizer and reuse the other 19 independent fits. This is a targeted sensitivity check on existing pilot, not a new independent preregistered fit:

| Model | 347 train points | 128 heldout points | Wins |
|---|---:|---:|---:|
| Bose86 | 737.8531 | 306.9166 | 6 |
| Burkert | 849.5138 | 376.4663 | 4 |
| PIS | 472.0268 | 231.4436 | 10 |

PIS remains better by 75.4730, but Bose becomes second. [Selection receipt](checks/sparc-selection-and-f583-normalization.json). The change of population and sample point count means the two aggregate differences are not a formal test statistic. Neither radial holdout is a galaxy-level out-of-sample test; even training-only eligibility is selected and conditions on fixed baryonic residuals. Original total-positive model constraint uses positions/baryonic data at all radii, not heldout speeds, so is distinct from eligibility leakage.

## 4. F583-4: the normalization bridge and measurement resolution

[PR2 F583-4 projection](https://github.com/knowledgemystery-ai/Dark-Matter/blob/5c75413ce8f40073cf4951ae3dec48ec89d16db7/kinetics/INDEPENDENT-HALO-F583-4-CORE-PROJECTION-2026-11-26.md) has all 12 observation rows exactly matching the pinned mirror and displayed official origin. Its metadata D53.3+-10.7 Mpc, i55+-10deg, Q1, disk scale1.93kpc match origin. The old angular benchmark R=.6 at 49Mpc rescaled to .652653kpc at 53.3 Mpc. With critical normalization and V0=44.1 held fixed, Eq53 gives 86.20496eV at original .6kpc and **82.65453eV** at rescaled .652653kpc; this is a conditional coordinate scaling, not a new fit, consistent with m~D^-1/2. The distance-only +- quoted D span is 75.43–92.45eV under that fixed shape, not a statistical mass confidence interval. Local inclination-only velocity factor gives fractional mass sensitivity ~3.06%, distance ~10.04%; geometry and baryons need joint nuisance modeling.

For PR2 F7000 capped core, archived rounding19.173pc/.0742arcsec, first sample radius220pc (11.47x radius scale), fixed-mass max speed contrast 7.976e-6 km/s, diagonal norm 2.314e-6; fixed-R comparison .07092 km/s is not fixed mass. Source projection implementation inspected; actual solver not rerun. Neither contrast is a measured significance; instrument response synthetic, source not an observational fit. Evidence against using the formal ideal cusp/rounding alone as an empirical signature at this sampling.

## 5. Publication baseline and required fair future method

[Li et al. 2020, ApJS 247 31](https://doi.org/10.3847/1538-4365/ab700e), [catalog](https://cdsarc.cds.unistra.fr/viz-bin/cat/J/ApJS/247/31), [primary PDF](https://astroweb.case.edu/ssm/papers/ApJSv247n31.pdf) already fits 175 SPARC galaxies with seven profiles, nuisance D/i and stellar M/L. Source primary Sec2.3 and likelihood read; fiducial .5/.7 with .1dex lognormal M/L and catalog Gaussian D/i priors. Use this as existing comparator methodology and data (not compare mismatched fixed-pilot scores to its marginalized outputs). For an actual Paper I observational candidate, prepare independently reviewed protocol including true fixed/global m scan, valid shape-specific normalization and compact-halo cutoff, distance/inclination (including correlated effects on radii/velocities), stellar nuisance and systematics, fair halo comparators, and pre-data eligibility plus galaxy-level predictive holdouts. Need recover original 2001 raw fit procedure separately. No topic choice and no main fit until gates.
