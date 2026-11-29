"""Conditional cooling-interval ceiling on positive production in the vacuum portal."""
import argparse
from hashlib import sha256
import json
from pathlib import Path

import numpy as np
from scipy.special import gammaincc, gamma, k1e, roots_legendre

from boost_axis_elastic_heat_reference import leptons
from fd_number_heat_state_reference import evaluate
from fd_portal_qcd_window_switch_off import EOS
from sm_dark_entropy_exchange_reference import MPL, StandardModel
from timelike_portal_onsager_coverage_reference import V, factor, mchi, width

PIN = '1b1b18a5f48cbfffafc955279f641f8300e2f09c0e6ec754dc01d8c84e9e4d8f'


def mb_pair(T, order):
    # Positive pair products bounded by exp(-q/T). The q integral gives T K1.
    # Reference sign convention includes two dark particles in the count.
    lo = 2*mchi
    hi = max(2*V, 100*T, 2*max(leptons))
    w,u = roots_legendre(order)
    z = (1.+w)/2
    tail = 48*factor*T*np.sqrt(np.pi*T/2)*(1+3*T/(8*hi))*T**2.5*gamma(2.5)*gammaincc(2.5,hi/T)
    tail = max(tail,np.nextafter(0.,1.))
    E0 = sorted({lo,hi,V,*(2*j for j in leptons),
                 *(V+j*width for j in (-1000,-300,-100,-30,-10,-3,-1,1,3,10,30,100,300,1000)),
                 *(T*j for j in (1,2,4,7,10,15,22,35,50,70,90,100))})
    E0 = [x for x in E0 if lo<=x<=hi]
    a,b=np.array(E0[:-1]),np.array(E0[1:])
    r=np.sqrt(np.log(b/a))
    E=a[:,None]*np.exp((r[:,None]*z)**2)
    dE=E*(r[:,None]**2*z[None,:])*u[None,:]
    ss=E**2
    vv=factor*(ss+2*mchi*mchi)*E**3*np.sqrt(np.maximum(1-(lo/E)**2,0.))
    aa=sum((1+2*m*m/ss)*np.sqrt(np.maximum(1-4*m*m/ss,0.)) for m in leptons)
    x=E/T
    q=2*np.sum(vv*aa*T*k1e(x)*np.exp(-x)*(2*E*dE)/((ss-V*V)**2+(V*width)**2))
    return np.array([q,tail])


def run(eos_path, reference):
    if sha256(eos_path.read_bytes()).hexdigest()!=EOS or sha256(reference.read_bytes()).hexdigest()!=PIN:
        raise ValueError('Need exact EOS and direct x=2.16 endpoint')
    a=json.loads(reference.read_bytes())
    x,ts,eta,ld=a['live'][-1][:4]
    eos=StandardModel(eos_path)
    n0=evaluate(.9,0.,nodes=168)['n']
    visible_comoving=np.exp(3*x)*eos.state(ts)[2]
    rho=eos.state(ts)[0]+evaluate(np.exp(ld),eta,nodes=168)['rho']
    local_slope=float(np.exp(3*x)*mb_pair(ts,40).sum()/(n0*np.sqrt(rho/3)/MPL))
    if not local_slope>a['live_source'][-1][0]>0.:
        raise ArithmeticError('Archived live number must be within local positive bound')

    def interval(lo,hi,phase,thermal):
        # Valid along a cooling interval only if the net energy flow is from
        # the visible bath to dark and its starting visible comoving entropy
        # does not exceed visible_comoving.
        nodes,w=roots_legendre(thermal)
        knots=sorted({lo,hi,*(t for t in np.exp(eos.gs.x) if lo<t<hi)})
        S=np.zeros(2)
        for left,right in zip(knots[:-1],knots[1:],strict=True):
            mid=(right+left)/2
            h=(right-left)/2
            for z,k in zip(nodes,w,strict=True):
                T=mid+h*z
                ev,_,sv,cv=eos.state(T)
                hv=np.sqrt(ev/3)/MPL
                S+=h*k*(mb_pair(T,phase)*cv/(T*sv*sv*hv))
        return S*(visible_comoving/(3*n0))

    ranges=((.05,ts),(.01,.05),(.01,.03),(.01,.02))
    out=[]
    for lo,hi in ranges:
        first=interval(lo,hi,24,6)
        second=interval(lo,hi,40,10)
        err=abs(float(first.sum()-second.sum()))
        if err>1e-8*second.sum():
            raise ArithmeticError(('Unresolved analytic-envelope quadrature',lo,hi,err))
        out.append(dict(low_T=lo,high_T=hi,conditional_budget_per_original_count=float(second.sum()),
                        high_energy_tail_upper=float(second[1]),quad_difference=err))
    return dict(scope='Upper bound on positive production only; no subtraction or bound on inverse losses.',
                needs='Net visible-to-dark heat throughout each cooling interval and the stated visible entropy cap.',
                source_sha256=PIN,eos_sha256=EOS,anchor_x=x,anchor_T=ts,
                visible_comoving_entropy_per_original_count=float(visible_comoving/n0),
                local_positive_number_slope_ceiling=local_slope,local_live_slope=a['live_source'][-1][0],
                intervals=out)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('eos_path',type=Path)
    p.add_argument('reference',type=Path)
    print(json.dumps(run(**vars(p.parse_args())),indent=2,allow_nan=False))
