# Round 015 — raw alternate live profiles and conservative reduction

Phase 0; no topic selection. Source PR2 head 5c75413ce8f40073cf4951ae3dec48ec89d16db7. Read actual [endpoint audit](https://github.com/knowledgemystery-ai/Dark-Matter/blob/5c75413ce8f40073cf4951ae3dec48ec89d16db7/kinetics/fd_portal_nonthermal_endpoint_audit.py), [conservative reconstruction](https://github.com/knowledgemystery-ai/Dark-Matter/blob/5c75413ce8f40073cf4951ae3dec48ec89d16db7/kinetics/fd_portal_nonthermal_conservative_profile.py) (blob 6bb6e839a7397928049973d22d1d2205416ed96c), and [bilinear local live report](https://github.com/knowledgemystery-ai/Dark-Matter/blob/5c75413ce8f40073cf4951ae3dec48ec89d16db7/kinetics/FD_PORTAL_ELASTIC_BILINEAR_LOCAL_LIVE.md). [Machine receipt](checks/live-profile-reduction-015.json) pins five gzip inputs and two comparison receipts by Git blob; gzip CRC32/ISIZE verified in actual JS execution. [Standalone replay](checks/live-profile-reduction-015.cjs) contains the executed reduction algorithm and Node blob-verification wrapper; standalone entrypoint not separately run. Evidence commits 104ef15df4b050113136249a237132001344e4dd and 759fded2b282506b139a82548ef36f777841adfc.

## 1. Ten retained states and cell constraints

Three baseline meshes (256/16,512/32,1024/32) and one actual +/- bilinear-local witness pair (512/32), ten frozen/finite states. Independent 16/32-node Gauss-Legendre cell integration with compensated summation. At terminal alpha=D0 exp(-x_terminal), K(q)=(alpha*q)^2/(hypot(m,alpha*q)+m), measure dV=2 D0^3 q^2 dq/pi^2; use recorded observable scale for readout. Occupation increment N/L+slope*(q-C), L=integral dV, C=mean(q); slope=(N/L)*(K(q_pivot)-mean(K))/cov(q,K). Covariance positive on nondegenerate cells because q,K increase. Preserve cell number and target kinetic moment except terminal fallback. Monotone background bounds and affine endpoint extremes certify interval admissibility. Extremal FD fills in phase-volume coordinates bound feasible kinetic energy at fixed total number.

All ten unconstrained affine reconstructions violate lower occupation bound only at q=64 (minimum -5.924030199665804e-20). Target moment feasible but within 3.4519854609658192e-9 to 3.818492592875813e-9 of upper full kinetic range; not proof of infeasibility of all continuous profiles. Final cell constant gives interval bounds [2.5834462807479805e-20,0.3479170900946656]. Max normalized total variation number defect 3.596208769210467e-16; kinetic defect 3.1118638417553257e-15; max tail warm share 1.4093212046496513e-10. Max pivot number/event discrepancy 7.327471962526033e-14; max quadrature change 1.3322676295501878e-15; max archived reconstruction discrepancy 7.882583474838611e-15. True terminal dark pressure-work/heat residual reaches 1.6508211328208024e-4 on included meshes; not exact continuum closure.

Baseline frozen warm relative errors against events:

| radial | pivot measure | global linear | cell constant | affine + tail fallback |
|---|---:|---:|---:|---:|
|256|6.262682947979492e-4|2.250302288976158e-3|1.526119416404903e-3|9.365891472150611e-4|
|512|1.5649751369206655e-4|5.621778379671927e-4|3.813242035710651e-4|2.3405699513001643e-4|
|1024|3.914312235298034e-5|1.4054270600394325e-4|9.53412948145882e-5|5.8531697797237214e-5|

Conditional on retained states/readout, not certified physical discretization order; pivot is discrete.

## 2. Distinguish original checkpoint from terminal state

Initial comparison erroneously paired terminal arrays with original-checkpoint summary and found 1.4272602162601093e-18 absolute mismatch. Original-checkpoint frozen and finite odd triples match archived 512 summary exactly, including live warm 3.74913325007987e-16. Terminal live odd warm instead 3.7633738646799737e-16 (relative shift 0.0037983751577248537), frozen 3.776118886681692e-16. Terminal readout not original checkpoint even though weights use original observable scale. Original frozen heat ratios minus/plus -8.493206138382448e-14 and +8.570921750106208e-14; terminal -3.96088717380394e-11 and +3.960987093876156e-11. Separate stored states, not contradiction or continuously frozen constraint. Original odd comparison only; terminal even recorded but original even not replayed.

## 3. Cancellation-sensitive representation counterexample

Terminal +/- half-difference of actual event number = -5.406328406554706e-20; pivot -5.406452483646589e-20, cell constant -5.406452483646589e-20, number-conservative affine fallback -5.406411124615961e-20. Ordinary global linear gives +1.004991191591304e-17, opposite sign and 185.89162847984576 times event magnitude. Not measured physical effect or proof every linear reconstruction fails: this interpolation does not constrain cell numbers. Small contrasts sensitive despite close absolute moments. Terminal warm odd ratios to event warm odd: pivot 1.0001458972807065, global linear 1.0005341349644254, constant 1.0003615251994225, affine fallback 1.0002182228573944. All four retain warm contrast sign; number inference representation-dependent. Use exact number or number-conservative reconstruction. No transfer-function or scalar inference.

## 4. Parallel intake

New upstream [PR26](https://github.com/IskanderAbdullin/Dark-Matter/pull/26), head 87494317f236c24c773f17c01e6ea31ff1a52190, base d4b44fe3891fc9a59e7005fd5a0b0b46cc84c362. Actual patch and round015 result read, empty discussion. Reports four same-source fixed-vector archived matches, 513 paired heat trace locations and six entropy ratios, D026. Parallel results not rerun here. Fork [PR6](https://github.com/knowledgemystery-ai/Dark-Matter/pull/6), head 8952281f9b904bd1af807b273c236c5b6b4169a9, two-file patch and empty discussion read. Old 1-expit(logit) vs expit(-logit) at ten manufactured values: 0: 0.5 vs 0.5; 10: 0.000045397868702390376 vs 0.000045397868702434395; 30: 9.348077867343818e-14 vs 9.3576229688393e-14; 35: 6.661338147750939e-16 vs 6.305116760146985e-16; 36: 2.220446049250313e-16 vs 2.319522830243569e-16; 37: 0 vs 8.533047625744066e-17; 40: 0 vs 4.248354255291589e-18; 50: 0 vs 1.9287498479639178e-22; 100: 0 vs 3.720075976020836e-44; -100: 1 vs 1. Binary64 cancellation, not new physical failure. No phase-space replay, source correction acceptance or regression rerun. Delta trees/history/all-PR assessment incomplete.

## Next

Remaining seven alternate raw gzip pairs (bilinear-local 1024, bilinear-union/refined local 512/1024, tolerated 1e-6/1e-7 at 512); separate readouts; original Halpha aggregation, raw CLASS and corpus gaps. Initial 19-card batch exceeded tool-call limit; five-card scope completed; no claim for other raw cards. No merge, source edit, topic lock, submission or independent acceptance.
