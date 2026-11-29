"""Challenge the frozen jump error at archived actual endpoint occupations."""
import argparse,gzip,json
from hashlib import sha256
from pathlib import Path
import numpy as np
from scipy.special import expit

from fd_portal_finite_nonthermal_bath import (EOS,PIN,StandardModel,ExtendedEOS,CombinedExpansion,
    recover_visible_temperature,recover_with_safe_bracket,PositivePortal,free_background,hubble)
from fd_portal_nonthermal_elastic_jump import weights,elastic_rows,leptons


def run(eos,restart,archive):
    for p,h in ((eos,EOS),(restart,PIN)):
        if sha256(p.read_bytes()).hexdigest()!=h:
            raise ValueError('Exact held state inputs are required')
    a=archive.read_bytes()
    raw=gzip.decompress(a) if archive.suffix=='.gz' else a
    v=json.loads(raw)
    if (v['eos_sha256'],v['restart_sha256'],v['interpolation'],v['multipliers'])!=(EOS,PIN,'occupation',[1]):
        raise ValueError('Wrong archived endpoint model')
    o=v['endpoint_profile']
    _,T0,eta,l0,*_=json.loads(restart.read_bytes())['live'][-1]
    d=np.exp(l0)
    m=o['fermion_mass']
    x=o['terminal_expansion']
    if o['initial_eta']!=eta or o['dark_chart_D0']!=d:
        raise ArithmeticError('Dark chart metadata differs')
    attach='lower_eos_join_temperature' in v
    sm=ExtendedEOS(eos) if attach else StandardModel(eos)
    recovery=recover_with_safe_bracket if attach else recover_visible_temperature
    p=PositivePortal(tuple(v['pair_orders']),75.)
    eos_for_clock=sm if not attach or v['stop_visible_chart_temperature']<.0098 else sm.original
    chart=CombinedExpansion(eos_for_clock,p,192)
    T,_,ell=chart.drift_chart([T0,eta,l0],x)
    D=np.exp(ell)
    data=o['trajectories'][0]
    pcom=np.asarray(o['comoving_pivots'])
    vol=np.asarray(o['control_volume'])
    N=np.asarray(data['cell_number_increment'])
    e0=np.hypot(m,d*pcom*np.exp(-x))
    T_actual=recovery(sm,T,data['visible_entropy_shift']*np.exp(-3*x))
    rho_dark=free_background(x,d,eta,168,96.)[1]
    pref=d*np.exp(-o['observable_expansion'])
    out=[]
    for TL,live in ((T,False),(T_actual,True)):
        H=hubble(sm.state(TL)[0],rho_dark+(np.exp(-3*x)*(N@e0) if live else 0.))
        vals=np.zeros(3)
        for mass in leptons:
            for E,W in elastic_rows(TL,D,mass,28,42.):
                q=np.sqrt((E-m)*(E+m))*np.exp(x)/d
                retain=q<=pcom[-1]
                f=expit(eta-np.hypot(m,d*q)/d)
                if live:
                    f+=np.interp(q.ravel(),pcom,N/vol).reshape(q.shape)
                if np.any(retain&((f<0)|(f>1))):
                    raise ArithmeticError('Invalid retained endpoint occupancies')
                J=W*f[:,:,None]*(1-f[:,None,:])*(retain[:,:,None]&retain[:,None,:])
                F,F1,F2=weights(q,pref)
                gain=F[:,None,:,1]-F[:,:,None,1]
                step=q[:,None,:]-q[:,:,None]
                pred=step*F1[:,:,None,1]+.5*step**2*F2[:,:,None,1]
                vals+=np.array([np.sum(J*gain),np.sum(J*abs(gain)),np.sum(J*pred)])
        vals*=np.exp(3*x)/H
        out.append(dict(live=live,T=TL,H=H,warm_exact=float(vals[0]),warm_activity=float(vals[1]),
                        tay_signed_error=float((vals[2]-vals[0])/vals[0])))
    return dict(scope='Two local endpoint checks, not a full live-integrated collision generator.',
                source_sha256=sha256(raw).hexdigest(),cases=out)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    for name in ('eos','restart','archive'): p.add_argument(name,type=Path)
    print(json.dumps(run(**vars(p.parse_args())),indent=2,allow_nan=False))
