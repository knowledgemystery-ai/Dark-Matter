# Round 016 — complete alternate raw witness-pair reduction and crossed BEST gate

Phase 0, source PR2 pinned at 5c75413ce8f40073cf4951ae3dec48ec89d16db7; continuation of [round015](live-profile-conservative-reduction-015.md). Fourteen previously unprocessed compressed cards and two baseline cards were fetched as base64 from the pinned Git tree, decoded with CRC32 and ISIZE verification, and reduced independently with the existing round015 16/32-node Gauss-Legendre cell method. Matching EOS/restart, mesh, interpolation, cutoffs, multipliers and append settings checked; +/- witness hashes and opposite strengths agree. [Machine receipt](checks/live-profile-reduction-016.json) contains exact blob IDs, sizes, CRCs and numeric contrasts. [Replay wrapper](checks/live-profile-reduction-016.cjs) is constructed from the executed reduction algorithm; its Node entrypoint was not separately executed. No evolution rerun.

## 1. Representation and cancellation

For all 28 new frozen/finite states unconstrained two-moment affine reconstruction violates the occupation lower bound only at the final pivot q=64. The same number-conservative constant tail fallback gives certified bounds [2.583018614616859e-20, 0.34791497437387864]. Max integrated absolute cell number defect / total absolute increment 3.4133246079541655e-16; terminal kinetic defect 9.60299746796896e-16; 16/32-node change 1.3322676295501878e-15. These are discrete reconstruction checks, not a continuum convergence result or physical entropy proof. Together with round015 all eight alternate +/- pairs have now been reduced (19 distinct raw cards including the three baselines; 38 frozen/finite states).

| Scenario | Event terminal odd number | Ordinary linear odd number | Conservative affine odd number | Linear/event ratio | Event terminal odd warm |
|---|---:|---:|---:|---:|---:|
|local1024|-4.7590596e-20|2.4723258e-18|-4.7591423e-20|-51.9499|3.76341504e-16|
|union512|-4.2188279e-20|-3.2874763e-19|-4.2180421e-20|7.79239|1.39158281e-16|
|union1024|-4.0895809e-20|-1.1200067e-19|-4.0893328e-20|2.73868|1.39160596e-16|
|refined512|1.4351377e-19|4.2669463e-18|1.4351005e-19|29.7320|2.73337351e-16|
|refined1024|1.3870206e-19|1.1669839e-18|1.3869461e-19|8.41360|2.73340945e-16|
|tol1e6|1.1950692e-19|2.8971554e-18|1.1951395e-19|24.2426|1.53623307e-16|
|tol1e7|2.0431361e-21|5.6199478e-19|2.0414818e-21|275.065|3.93331227e-17|

The local1024 pair reproduces the sign reversal seen at 512 in round015, at smaller but still large magnitude (linear/event -51.94988137346068). Across the seven new pairs absolute linear/event number ratio spans 2.7386832524271845 to 275.06477732793525. In the seven frozen pairs the event number odd is exactly zero, while global linear interpolation produces a nonzero odd number in every case. Conservative modes preserve live sign; the largest affine relative error in the cancellation-sensitive odd number is 0.0008097165991902688. Warm sign is retained and affine warm contrast relative error is at most 0.0002050474037602612. No inference that these hypothetical witness distortions are measured physical uncertainty; the number residual is sensitive to unconstrained interpolation, even where absolute distribution moments appear close. Even/odd arithmetic uses matched stored baseline; compact receipt retains selected contrasts rather than all cell arrays.

## 2. Original checkpoint versus terminal readout

All seven original frozen and live warm odds match the previously read archived summaries in [round014](checks/reservoir-live-witness-ris-014.json) exactly in binary64. Their terminal live odds are larger by 0.30696% to 0.38404%; original and terminal frozen heat residuals differ, most notably refined 129-point at about 9.93e-14 versus 1.72e-10. No continuously imposed heat equality follows from the original sampled frozen condition. Terminal readouts cannot be substituted into the original-checkpoint summaries. No scalar/CLASS or cosmological inference.

## 3. New upstream PR27

[PR27](https://github.com/IskanderAbdullin/Dark-Matter/pull/27), head ff72bed8edbbb49def1f3a9170c97271ddc3a0a6, two-file patch and empty merged discussion inspected. A complete crossed 2x2 of (grid size, Monte Carlo sample count) is required for its preliminary gate. Independently enumerated all 512 subsets of a 3x3 grid and compared the patch's intersection predicate with explicit rectangle enumeration: 0 disagreements, 178 complete, 204 false positives under the old cardinality criteria among 382 old passing subsets. Repeated diagonal pairs also pass the old four-record/distinct-axis rule but fail the new rule. This is a combinatorial guard check, not verification of physical rates or convergence, and does not imply BEST execution or independent review acceptance. Existing full-corpus and scientific gates remain open.

## Next

Seven remaining raw pairs are closed at static reduction scope. Next: original H-alpha aggregation with exact normalization/sample handling; raw CLASS inputs/outputs and outstanding PR1 continuum/chemical evidence; reconcile changed trees/history/reviews. PR1 and PR2 remain PARTIAL. No topic selection, merger, external submission, or independent acceptance.
