# A shape-independent finite-cap central-response bound (preliminary audit)

Scope: elementary audit synthesis of existing PR1 lowered halo density formula and PR2 geometric cap/capped core arguments. No manuscript selection, physical formation result, literature priority or independent review. The particular clipped and shifted Bose occupations in PR2 are not the only bounded isotropic energy DFs.

Let the same one-particle phase-space occupation obey 0<=f(q,r)<=F, with F finite. For an isotropic stationary energy-only distribution with an escape cutoff, define the binding energy s=psi-q^2 and f=G(s) for s>0, zero otherwise. In dimensionless variables q=p/(sqrt(2)mV0),
  
    I(psi)=int_0^sqrt(psi) q^2 G(psi-q^2) dq
          = (1/2) int_0^psi sqrt(psi-s) G(s) ds,
    I'(psi)=(1/4) int_0^psi G(s)/sqrt(psi-s) ds
           = (1/2) int_0^sqrt(psi) G(psi-q^2) dq.

This derivative exists and is continuous for bounded measurable G on finite binding intervals (integrable square-root kernel); no derivative of G or smooth escape edge is needed. In the untruncated energy-only version the same response formula follows by changing integration variables, provided the density moment is finite and the upper tail vanishes sufficiently for the integral identity. We use the finite-support statement here.

For any fixed local I>0 and cap F, define q*=(3I/F)^(1/3). Among nonnegative radial occupations with this count, the filled ball f*=F 1_(q<q*) maximizes int f dq. Indeed (q^2-q*^2)(f-f*)>=0 everywhere and int q^2(f-f*)dq=0, implying int f dq<=F q*. This is a simple rearrangement argument closely related to PR2's phase-capacity minimizer. It yields

    0<=I'(psi)<=(3I)^(1/3)F^(2/3)/2.

In the spherical self-gravitating one-component Poisson model with regular center, x=I/I0, y=psi0-psi, xi=r/R and y'=Q/xi^2, Q'=xi^2 x. Since I'(psi)>=0, x<=1, hence 0<=y<=xi^2/6. Because I<=I0, integration of the susceptibility bound gives the global model inequality inside the support

    0 <= 1-x(xi) <= kappa_max xi^2,
    kappa_max = 3^(1/3) (F/I0)^(2/3)/12.

In particular x=1-I'(psi0) xi^2/(6 I0)+o(xi^2) for finite F, even if G is not monotone or is discontinuous at its escape edge. This is a statement about an energy-only isotropic stationary component with finite cap and regular Poisson center; anisotropic distributions, multi-component singular gravity, coherent fields and changing occupation transport are not covered. The cap bound is sharp as an inequality for local moments (a waterbag attains it for fixed I and compatible support); it is not a claim that an entire halo saturates the global density bound.

An ideal exactly critical Bose DF instead has x=1-A xi+O(xi^2), A=0.5539795457971796. Thus no finite F energy-only model with fixed I0>0 has that exact central slope, even if the density is fitted well outside a small inner region. This conclusion is stronger than evaluating one clipped ansatz but is a direct consequence of already-known moment rearrangement and local Poisson equations, not established literature novelty.

For an illustrative arithmetic comparison only, choose the untruncated ideal central I0=sqrt(pi) zeta(3/2)/4=1.1575786866970583; this fixes the normalization rather than imposing that every capped halo has the same I0. For F=7000, the inequality gives kappa_max=39.8924629984001; the ideal linear tangent equals the upper quadratic decrement at xi=0.013886822325796156. This intersection is not an exact crossover radius or rigorous exclusion at finite xi, since the ideal target has higher-order terms and the bound may be far from saturated. The source's particular shifted/clipped rounding scale is of order sqrt(6 log(1+1/F)), about 0.029275956662137285 for 7000. Do not replace the shape-specific radius by the tangent intersection.

Cross-PR connection: a demonstrated upper cap for a primordial resolved distribution would be transported by collisionless evolution (and cannot increase under mass-preserving convex averaging), so the finite-cap density bound would apply to any reachable isotropic stationary halo of the specified class. The counterfactual near-packed caps F=1 or F=200000 are *imposed inputs*, not such demonstrated primordial caps. The PR2 86-eV scalar ballistic/CLASS controls cannot establish a physical cap or actual halo reachability. The ideal thermal BE initial distribution is itself unbounded, so its mixing obstruction requires the excess-mass comparison instead, not this cap argument.

Sources: [PR1 lowered equilibrium](https://github.com/IskanderAbdullin/Dark-Matter/blob/90c141722376dab64e4cd10422d545474817787c/continuation-04/papers/04-critical-lowered-bose-casimir.md), [PR2 capped core](https://github.com/knowledgemystery-ai/Dark-Matter/blob/5c75413ce8f40073cf4951ae3dec48ec89d16db7/kinetics/INDEPENDENT-HALO-BOSE-PRIMORDIAL-CAP-CORE-2026-11-26.md), [PR2 cold phase capacity](https://github.com/knowledgemystery-ai/Dark-Matter/blob/5c75413ce8f40073cf4951ae3dec48ec89d16db7/kinetics/INDEPENDENT-SCALAR-COLD-OCCUPATION-PHASE-CAPACITY-2026-11-26.md), [Dehnen 2005](https://doi.org/10.1111/j.1365-2966.2005.09099.x), [Madsen 1990](https://doi.org/10.1103/PhysRevLett.64.2744). The latter abstract is accessible; complete Madsen argument not checked this round. [Arithmetic](checks/finite-cap-central-bound.json). No new physical solver or selection gate.
