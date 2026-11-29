"""Reconstruct within-volume perturbations constrained by each cell's two moments."""
import argparse,gzip,json
from pathlib import Path
import numpy as np
from numpy.polynomial.legendre import leggauss
from scipy.special import expit


def audit(file:Path):
    raw=file.read_bytes()
    a=json.loads(gzip.decompress(raw) if file.suffix=='.gz' else raw)
    o=a['endpoint_profile']
    q=np.array(o['comoving_pivots'])
    d=o['dark_chart_D0']
    m=o['fermion_mass']
    edge=np.r_[0.,(q[:-1]+q[1:])/2.,q[-1]]
    alpha=d*np.exp(-o['terminal_expansion'])
    beta=d*np.exp(-o['observable_expansion'])
    def K(p): return p*p/(np.hypot(m,p)+m)
    def measure(x):
        y=K(beta*x)
        warm=expit(np.log(np.maximum(x,1e-200)/32.)/.18)
        return np.stack((np.ones_like(x),y,y*warm),axis=-1)
    v,w=leggauss(12)
    midpoint=(edge[1:]+edge[:-1])/2.
    half=(edge[1:]-edge[:-1])/2.
    X=midpoint[:,None]+half[:,None]*v
    W=2*d**3/np.pi**2*half[:,None]*w*X*X
    L=W.sum(axis=1)
    C=(W*X).sum(axis=1)/L
    Kq=K(alpha*X)
    avgK=(W*Kq).sum(axis=1)/L
    cov=(W*(X-C[:,None])*(Kq-avgK[:,None])).sum(axis=1)/L
    if np.any(cov<=0):
        raise ArithmeticError('Degenerate cell energy moment')
    background=expit(o['initial_eta']-np.hypot(m,d*X)/d)
    baseN=(W*background).sum(axis=1)
    baseK=(W*background*Kq).sum(axis=1)
    u=(v+1)/2
    z3delta=edge[1:]**3-edge[:-1]**3
    def feasibility(N):
        nt=baseN+N
        f=nt/L
        if np.any((f<0.)|(f>1.)):
            raise ArithmeticError('Cell total mass outside physical range')
        # Uniform phase-volume coordinate u; never subtract nearly equal
        # edges when checking the allowed kinetic moment of a sparse tail.
        lo=np.cbrt(edge[:-1,None]**3+z3delta[:,None]*f[:,None]*u)
        hi=np.cbrt(edge[1:,None]**3-z3delta[:,None]*f[:,None]*u)
        low=nt*(K(alpha*lo)@(w/2))
        high=nt*(K(alpha*hi)@(w/2))
        target=baseK+N*K(alpha*q)
        denom=np.maximum(np.abs(high-low),1e-290)
        return (target-low)/denom,(high-target)/denom
    rows=[]
    for p in (o['frozen_trajectory'],*o['trajectories']):
        N=np.asarray(p['cell_number_increment'])
        av=N/L
        slopes=av*(K(alpha*q)-avgK)/cov
        delta=av[:,None]+slopes[:,None]*(X-C[:,None])
        def valid(q,z): return expit(o['initial_eta']-np.hypot(m,d*q)/d)+z
        endpoints=np.column_stack((edge[:-1],edge[1:]))
        ep=valid(endpoints,av[:,None]+slopes[:,None]*(endpoints-C[:,None]))
        sample=np.r_[valid(X,delta).ravel(),ep.ravel()]
        sampled=valid(X,delta)
        violation=np.any((sampled<0.)|(sampled>1.),axis=1)|np.any((ep<0.)|(ep>1.),axis=1)
        indices=np.flatnonzero(violation)
        lo_margin,hi_margin=feasibility(N)
        if any(indices!=len(q)-1):
            raise ArithmeticError("A nonterminal cell violated physical bounds")
        affine_minimum=float(sample.min())
        stored=W*delta
        M0=stored.sum(axis=1)
        M1=(stored*Kq).sum(axis=1)
        absolute_N=max(abs(N).sum(),1e-290)
        absolute_K=max(abs(N*K(alpha*q)).sum(),1e-290)
        if abs(M0-N).sum()>4e-14*absolute_N or abs(M1-N*K(alpha*q)).sum()>4e-14*absolute_K:
            raise ArithmeticError('Reconstructed cell-number and cell-energy moments do not close')
        tail_fallback=bool(len(indices))
        if tail_fallback:
            delta[-1]=av[-1]
            ep[-1]=valid(endpoints[-1],av[-1])
        tail_slope=slopes.copy()
        if tail_fallback:
            tail_slope[-1]=0.
        endpoint_deltas=av[:,None]+tail_slope[:,None]*(endpoints-C[:,None])
        background_ep=valid(endpoints,0.)
        guaranteed_lo=background_ep[:,1]+endpoint_deltas.min(axis=1)
        guaranteed_hi=background_ep[:,0]+endpoint_deltas.max(axis=1)
        if np.min(guaranteed_lo)<0. or np.max(guaranteed_hi)>1.:
            raise ArithmeticError("Constant/affine bound could not certify full range")
        sampled=np.r_[valid(X,delta).ravel(),ep.ravel()]
        if np.any((sampled<0.)|(sampled>1.)):
            raise ArithmeticError("Number-preserving fallback is not physical at sampled points")
        stored=W*delta
        new_number=stored.sum(axis=1)
        new_kinetic=(stored*Kq).sum(axis=1)
        given=np.asarray(p['reference_observables'])
        recon=np.einsum('ij,ijk->k',stored,measure(X))
        piv=N@measure(q)
        rows.append(dict(reconstructed=recon.tolist(),pivots=piv.tolist(),events=given.tolist(),
            reconstructed_relative_to_events=(recon/given-1).tolist(),
            normalized_total_variation_number_error=float(abs(M0-N).sum()/absolute_N),
            normalized_total_variation_kinetic_error=float(abs(M1-N*K(alpha*q)).sum()/absolute_K),
            sampled_minimum=float(sampled.min()),sampled_maximum=float(sampled.max()),
            attempted_affine_minimum=affine_minimum,
            monotonic_background_interval_lower=float(guaranteed_lo.min()),
            monotonic_background_interval_upper=float(guaranteed_hi.max()),
            fallback_changes_terminal_energy=tail_fallback,
            fallback_normalized_number_defect=float(abs(new_number-N).sum()/absolute_N),
            fallback_normalized_kinetic_defect=float(abs(new_kinetic-N*K(alpha*q)).sum()/absolute_K),
            violated_cell_count=len(indices),violated_pivots=q[indices].tolist(),
            upper_feasibility_margin_in_full_kinetic_range=hi_margin[indices].tolist(),
            lower_feasibility_margin_in_full_kinetic_range=lo_margin[indices].tolist(),
            endpoint_signed_mass_fraction=float(N[-1]/N.sum()),
            endpoint_warm_share_of_absolute_increment=float(N[-1]*measure(q)[-1,-1]/given[-1])))
    diffs=[]
    for r,p in zip(a['multipliers'],rows[1:],strict=True):
        modes=('reconstructed','pivots','events')
        d={k:np.asarray(p[k])-r*np.asarray(rows[0][k]) for k in modes}
        qerr={k:((d[k]-d['events'])/abs(d['events'])).tolist() for k in modes if k!='events'}
        diffs.append(dict(multiplier=r,signed_correction_error_over_abs_event_correction=qerr))
    return dict(radial=a['radial'],segments=a['segments'],frozen=rows[0],finite=rows[1:],contrast=diffs)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('source',type=Path)
    print(json.dumps(audit(p.parse_args().source),indent=2,allow_nan=False))
