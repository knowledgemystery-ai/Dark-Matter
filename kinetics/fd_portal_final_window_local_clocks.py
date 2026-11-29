"""Compare local fixed-energy relaxation with net drift in the final finite FD window."""
import argparse
from hashlib import sha256
import json
from pathlib import Path

import numpy as np
from scipy.integrate import simpson

from fd_portal_combined_entropy_split_expansion import CombinedExpansion
from fd_portal_differential_reciprocity_reference import PositivePortal, integrate
from fd_portal_live_fixed_energy_collision_spectrum import fixed_energy,jac,eigen
from fd_portal_qcd_window_switch_off import EOS
from sm_dark_entropy_exchange_reference import StandardModel

LIVE_CORE = '1f182c0ad4f5098ba32629f7635fd32aa2bebd7166ea5b14a292b9a70fee2324'


def run(eos, trajectory):
    d=json.loads(trajectory.read_bytes())
    core=json.dumps([d.get('live'),d.get('pointwise')],sort_keys=True,separators=(',',':')).encode()
    if sha256(eos.read_bytes()).hexdigest()!=EOS or sha256(core).hexdigest()!=LIVE_CORE:
        raise ValueError('Need the exact finite lower-temperature trajectory and EOS')
    p=np.asarray(d['live'][::4])
    q=np.asarray(d['pointwise'][::4])
    sm=StandardModel(eos)
    lo=CombinedExpansion(sm,PositivePortal((13,36,26)),112)
    hi=CombinedExpansion(sm,PositivePortal((17,44,32)),168)
    result=[]
    for z,r in zip(p,q,strict=True):
        x, T, eta, ld=z[:4]
        td=np.exp(ld)
        a,_,_=fixed_energy(lo,z[1:4])
        b,_,H=fixed_energy(hi,z[1:4])
        mat=jac(b,3.e-4)
        response=eigen(mat)
        diff=np.abs(response-eigen(jac(b,6.e-4)))
        mesh=np.abs(response-eigen(jac(a,6.e-4)))
        err=np.maximum(diff,mesh)/np.maximum(abs(response),1e-20)
        if max(err)>7.e-5:
            raise ArithmeticError(('Final finite local rate not resolved',x,response,err))
        _,j,_,_=integrate(hi.p,T,2*eta,1.-T/td)
        eta_clock=4*j[0,0]/(H*hi.bath([eta,ld])['dn_deta'])
        if eta_clock<=0.:
            raise ArithmeticError('Positive isothermal chemical rate expected')
        result.append(dict(x=x,T=T,rates_over_H=response.real.tolist(), imaginary_rates_over_H=response.imag.tolist(),
                           discriminant_normalized=float((np.trace(mat)**2-4*np.linalg.det(mat))/np.linalg.norm(mat)**2),
                           mesh_and_step_relative=err.tolist(),
                           fixed_bath_chemical_over_H=float(eta_clock),net_dlog_count_dx=float(r[4]/(1.+z[7])),
                           local_density_jacobian=mat.tolist()))
    R=np.array([v['rates_over_H'] for v in result])
    sources=p[-1,7]-p[0,7]
    logN=float(np.log1p(p[-1,7])-np.log1p(p[0,7]))
    dlog=np.array([r['net_dlog_count_dx'] for r in result])
    closure=abs(simpson(dlog,x=p[:,0])-logN)
    if closure>2e-8:
        raise ArithmeticError(('Independent fractional count quadrature',closure))
    return dict(scope='Instantaneous two-dimensional fixed-total-energy collision Jacobian and separate net count on fixed line of history.',
                lack_of_transport_inference='Mode integrals are not a time-ordered fundamental matrix or a physical freezeout test.',
                eos_sha256=EOS,exact_trajectory_core_sha256=LIVE_CORE,rows=result,
                mode_rate_integrals=simpson(R,x=p[:,0],axis=0).tolist(),
                mode_panel_difference=abs(simpson(R,x=p[:,0],axis=0)-simpson(R[::2],x=p[::2,0],axis=0)).tolist(),
                net_count_gain_over_original=float(sources),net_log_count_gain=logN,count_quadrature_difference=float(closure))


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('eos',type=Path)
    p.add_argument('trajectory',type=Path)
    print(json.dumps(run(**vars(p.parse_args())),indent=2,allow_nan=False))
