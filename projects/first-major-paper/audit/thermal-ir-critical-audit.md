# Vacuum near-rest bound and entropy screen — round 007

Source https://github.com/IskanderAbdullin/Dark-Matter/blob/90c141722376dab64e4cd10422d545474817787c/kinetics/PHI-BOSE-NEAR-REST-THERMAL-ABSOLUTE-BOUND-2026-11-24.md (associated receipt pinned in [independent calculation](checks/pr1-thermal-ir-entropy-replay.json), [code](checks/pr1-thermal-ir-entropy-replay.cjs)). Four original logarithmic rate bounds reproduced within 3.64e-12. M=.1 GeV, daughter m2=.02 GeV, scalar b=86e-9 GeV, y=.001, g=4, fixed FD temperatures T1=.9,T2=1 GeV, Tphi=1 GeV, zero chemical potentials. Vacuum width 2.7501974166242444e-9 GeV. Parent momentum for scalar exactly at rest = 55813.9534883 GeV.

## Preliminary critical continuous BE extension (not reviewed)

Let E*=(M²-m2²+b²)/(2M), p*=sqrt((E*-b)(E*+b)), Y=asinh(p*/b). For b<=k<=K<E*, z=acosh(k/b), the exact parent interval is E_±(k)=M cosh(Y±z). Isotropic vacuum two-body decay gives the measure g Γ M²/(4π² p*) dE1 dk after converting angle to energy and p dp/E to dE. Its interval length is 2 M p*/b² sqrt(k²-b²). The lower endpoint decreases on this range, so E1>=E_-(K), E2>=E_-(K)-K. Forward plus reverse is at most f1(1+B)+f2 B. FD occupations are bounded by exp(-(E_i-µ_i)/Ti). For the continuous BE occupation and µphi<=b, B(k)<=Tphi/(k-b). Unlike a supremum bound, this remains integrable at a critical endpoint.

Set δ=K-b, I0=(2/3)sqrt(K+b) δ^(3/2), I1=2Tphi sqrt((K+b)δ). Since sqrt(k²-b²)<=sqrt(K+b)sqrt(k-b), a finite upper bound for absolute scalar count rate is

g Γ M³/(2π² b²) [exp(-(E_-(K)-µ1)/T1)(I0+I1) + exp(-(E_-(K)-K-µ2)/T2) I1].

The corresponding absolute energy rate is bounded by K times this result. No delta-function condensate is included. The 256 tested width/boost endpoint identities have relative deviations <=8.07e-13 and 1.11e-15. This is floating arithmetic, not interval verification or full kernel integration. Four critical log10 count-rate bounds are -23104.800176,-20820.003250,-15039.027071,-5944.956848 in natural units. In the first [86,86.1] eV band the original subcritical bound -23093.306185861 is reproduced; integrating the exponential parent envelope on a rectangular enclosing interval tightens it to -23111.766869387. These are specific fixed thermal vacuum envelopes, not numerical evidence of a physical cosmological condensate or a universal exclusion of production. Other processes, actual medium dispersion and nonthermal occupations are not bounded here. No independent review or novelty claim.

## Separate-sector adiabatic entropy

Two independently refined composite Simpson integrations (4096/8192) reproduce finite equilibrium g_dark=7.99167079497, vs archived 7.991670794968991. Massless count 8 differs by .1042%; temperature-ratio limits .55837226 and 1.11674452 reproduced, finite all-to-scalar value 1.11635681837. These are assumed equilibrium separate-sector adiabatic limits, not an integrated production or entropy history. Source receipt and raw numerical inputs are recorded in the linked replay.
