"""Contrast exported control volumes, event moments and a continuous profile."""
import argparse,gzip,json
from hashlib import sha256
from pathlib import Path
import numpy as np
from numpy.polynomial.legendre import leggauss
from scipy.special import expit


def audit(f:Path):
    raw=f.read_bytes()
    if f.suffix==".gz":
        raw=gzip.decompress(raw)
    m=json.loads(raw)
    e=m['endpoint_profile']
    d=e['dark_chart_D0']
    mc=e['fermion_mass']
    q=np.asarray(e['comoving_pivots'])
    v=np.asarray(e['control_volume'])
    f0=np.asarray(e['reference_grid_occupation'])
    edge=np.r_[0.,(q[:-1]+q[1:])/2,q[-1]]
    norm=2*d**3/(np.pi**2)
    np.testing.assert_allclose(v,(norm/3)*np.diff(edge**3),rtol=3e-15,atol=1e-22)
    ref=d*np.exp(-e['observable_expansion'])
    end=d*np.exp(-e['terminal_expansion'])
    def measure(u):
        p=ref*u
        K=p*p/(np.hypot(mc,p)+mc)
        w=expit(np.log(np.maximum(u,1e-200)/32.)/.18)
        return np.stack((np.ones_like(u),K,K*w),axis=-1)
    Eend=np.hypot(mc,end*q)
    g,w=leggauss(8)
    p=(q[1:,None]+q[:-1,None])/2+(q[1:,None]-q[:-1,None])/2*g
    W=norm*(q[1:,None]-q[:-1,None])*w/2*p*p
    cell=(edge[1:,None]+edge[:-1,None])/2+(edge[1:,None]-edge[:-1,None])/2*g
    weights=norm*(edge[1:,None]-edge[:-1,None])*w/2*cell*cell
    out=[]
    if m['interpolation']!='occupation' or m['columns']!=['number','endpoint kinetic','smooth q>32 endpoint kinetic']:
        raise ValueError('Audit expects the original three moments and occupation-increment interpolation')
    for i,case in enumerate((e['frozen_trajectory'],*e['trajectories'])):
        N=np.array(case['cell_number_increment'])
        df=N/v
        actual=f0+df
        if np.min(actual)<0 or np.max(actual)>1:
            raise ArithmeticError('Unphysical exported occupation')
        direct=np.asarray(case['reference_observables'])
        sum_pivot=N@measure(q)
        smooth_df=np.interp(p.ravel(),q,df).reshape(p.shape)
        smooth_f=expit(e['initial_eta']-np.hypot(mc,d*p)/d)+smooth_df
        if np.any((smooth_f<0)|(smooth_f>1)):
            raise ArithmeticError('Invalid interpolant at integration points')
        piecewise_linear=np.einsum('ij,ijk->k',W*smooth_df,measure(p))
        cell_constant=np.einsum('ij,ijk->k',weights*df[:,None],measure(cell))
        heat=case['transferred_heat']
        ledger=float((N@Eend+case['dark_pressure_work']-heat)/heat) if i else None
        out.append(dict(event_moments=direct.tolist(),pivot_moments=sum_pivot.tolist(),
                  pivot_vs_events=(sum_pivot/direct-1).tolist(),interpolated_increment_moments=piecewise_linear.tolist(),
                  interpolated_vs_pivot=(piecewise_linear/sum_pivot-1).tolist(),
                  cell_constant_moments=cell_constant.tolist(),cell_constant_vs_pivot=(cell_constant/sum_pivot-1).tolist(),
                  dark_pressure_work_relative_residual=ledger,min_actual=float(actual.min()),max_actual=float(actual.max())))
    result=[]
    names=('event_moments','pivot_moments','interpolated_increment_moments','cell_constant_moments')
    for multiplier,row in zip(m['multipliers'],out[1:],strict=True):
        f={k:np.asarray(out[0][k]) for k in names}
        delta={k:np.asarray(row[k])-multiplier*f[k] for k in names}
        error={k:((delta[k]-delta[names[0]])/abs(delta[names[0]])).tolist() for k in names[1:]}
        coefficient={k:(delta[k]/(multiplier**2*f[k])).tolist() for k in names}
        result.append(dict(multiplier=multiplier,signed_correction_error_over_abs_event_correction=error,
            normalized_correction=coefficient))
    return dict(scope='Retained late perturbations at actual dark fermion endpoint, not a CLASS input.',
        frozen_case=out[0],matched_finite_corrections=result,
        source_sha256=sha256(raw).hexdigest(),radial=m['radial'],segments=m['segments'],cases=out[1:])


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('source',type=Path)
    print(json.dumps(audit(p.parse_args().source),indent=2,allow_nan=False))
