"""Independent extensive-coordinate check of the final finite gross-rate window."""
import argparse
from hashlib import sha256
import json
from pathlib import Path

import numpy as np

from fd_portal_combined_entropy_split_expansion import CombinedExpansion
from fd_portal_differential_reciprocity_reference import PositivePortal
from scipy.integrate import solve_ivp
from scipy.optimize import brentq,root
from fd_portal_tabulated_entropy_split_expansion import hubble
from timelike_portal_onsager_coverage_reference import mchi
from fd_portal_final_window_gross_number import EOS, PIN
from sm_dark_entropy_exchange_reference import C,StandardModel


def extensive(eos, prior):
    a=prior.read_bytes()
    if sha256(a).hexdigest()!=PIN or sha256(eos.read_bytes()).hexdigest()!=EOS:
        raise ValueError('Exact restart and thermal EOS expected')
    start=np.asarray(json.loads(a)['live'][-1])
    sm=StandardModel(eos)
    stop=start[0]+np.log(sm.state(start[1])[2]/sm.state(.0107)[2])/3.
    x=np.linspace(start[0],stop,129)
    b=CombinedExpansion(sm,PositivePortal((17,44,32)),168)
    original=np.array([.90,0.,np.log(.90)])
    s0=b.entropy(0.,original)
    E0=b.energy(0.,original)
    N0=b.bath(original[1:])['n']
    prim=b.bath(start[2:4])
    x0=start[0]; A0=np.exp(3*x0)
    u0=np.r_[A0*prim['n']/N0,A0*(prim['rho']-mchi*prim['n'])/E0,
             b.energy(x0,start[1:4])/E0,start[5:7]]

    def state(xx,u):
        a0=np.exp(-3*xx)
        n=N0*u[0]*a0
        k=E0*u[1]*a0
        ev=E0*u[2]*a0-mchi*n-k
        if min(n,k,ev)<=0:
            raise ArithmeticError('Nonpositive extensive moment in lower window')
        T=brentq(lambda t:sm.state(t)[0]/ev-1.,b.lo,b.hi,xtol=4e-15)
        # Positive low-temperature chart: initialize at classical kinetic
        # energy, then invert the actual quantum moments with their Jacobian.
        tg=brentq(lambda g:(C*g**4+1.5*n*g)/k-1.,1e-7,(k/C)**.25,
                   xtol=4e-15)
        eg=mchi/tg+np.log(n/(4*(mchi*tg/(2*np.pi))**1.5))
        def residual(z):
            d=b.bath(z); D=np.exp(z[1])
            B,E,cv=d['dn_deta'],d['chemical_energy'],d['cv_fixed_number']
            rhs=np.array([d['n']/n-1.,(d['rho']-mchi*d['n'])/k-1.])
            J=np.array([[B,B*E/D],[B*(E-mchi),D*cv+B*E*(E-mchi)/D]])/np.array([n,k])[:,None]
            return rhs,J
        z=root(lambda z:residual(z)[0],[eg,np.log(tg)],jac=lambda z:residual(z)[1],tol=2e-12).x
        if max(abs(residual(z)[0]))>4e-13:
            raise ArithmeticError(('Kinetic-plus-scalar inverse residual at finite state',xx,residual(z)[0]))
        return np.r_[T,z]

    def rhs(xx,u):
        T,e,l=state(xx,u)
        d=b.bath([e,l])
        R,P,*_=sm.state(T)
        Q,entropy=b.collision(T,np.exp(l),e)
        H=hubble(R,d['rho'])
        A=np.exp(3*xx)
        W=3*(P+d['pressure'])*A/E0
        return [-A*Q[0]/(H*N0),-A*(3*d['pressure']+(Q[1]-mchi*Q[0])/H)/E0,
                -W,A*entropy/(H*s0),W]

    sol=solve_ivp(rhs,(x[0],x[-1]),u0,method='DOP853',t_eval=x,
                  rtol=8e-11,atol=1e-12,max_step=.035)
    if not sol.success:
        raise ArithmeticError('Kinetic extensive DOP853 solve did not finish')
    rows=[]
    for xx,u in zip(x,sol.y.T,strict=True):
        z=state(xx,u)
        led=[abs(b.entropy(xx,z)/s0-1.-u[3]),abs(b.energy(xx,z)/E0-1.+u[4])]
        rows.append(dict(log_a=xx,state=z.tolist(),comoving_number_ratio=u[0],
                         relative_entropy_added=u[3],normalized_work=u[4],
                         entropy_energy_absolute_defects=led))
    return rows


def compare(direct, independent, passive=None):
    p=json.loads(direct.read_bytes())
    q=json.loads(independent.read_bytes())
    if p['prior_sha256']!=PIN or p['eos_sha256']!=EOS:
        raise ValueError('Expected exact final-window direct data')
    a=np.asarray(p['live'])[:,(0,1,2,3,5,6,7)]
    b=np.asarray([[e['log_a'],*e['state'],e['relative_entropy_added'],e['normalized_work'],
                   e['comoving_number_ratio']-1.] for e in q])
    if a.shape!=(129,7) or b.shape!=a.shape or np.max(abs(a[:,0]-b[:,0]))>1e-14:
        raise ValueError('Independent histories must contain all identical output clocks')
    defect=np.max(abs(a-b),axis=0)
    ledgers=np.max([row['entropy_energy_absolute_defects'] for row in q],axis=0)
    if max(defect)>8e-8 or max(ledgers)>2e-7:
        raise ArithmeticError(('Independent lower-EOS trajectory did not resolve',defect,ledgers))
    from fd_portal_gross_fd_sandwich import box_sign
    margins=[box_sign(T,np.exp(ld),eta,t_radius=.008,eta_radius=.03)
             ['margin_over_monotone_forward_upper'] for _,T,eta,ld,*_ in a]
    out=dict(**p,extensive_max_defects=defect.tolist(),extensive_ledgers=ledgers.tolist(),
             extensive_matched_outputs=len(q),pointwise_uniform_box={
                 'scope':'Local boxes around saved states, not a proof of path containment between states.',
                 'log_temperature_half_width':.008,'eta_half_width':.03,
                 'minimum_margins':np.min(margins,axis=0).tolist()})
    if passive is not None:
        r=json.loads(passive.read_bytes())
        if (r['prior_sha256']!=PIN or r['eos_sha256']!=EOS
                or abs(r['x_start']-a[0,0])>1e-14 or abs(r['x_stop']-a[-1,0])>1e-14
                or max(r['independent_difference'])>2e-8):
            raise ValueError('Passive replay must use the exact same restart and finite clock interval')
        out['passive_gross_replay']=r
    return out


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    choices=p.add_subparsers(dest='mode',required=True)
    w=choices.add_parser('integrate')
    w.add_argument('eos',type=Path)
    w.add_argument('prior',type=Path)
    z=choices.add_parser('compare')
    z.add_argument('direct',type=Path)
    z.add_argument('independent',type=Path)
    z.add_argument('--passive',type=Path)
    d=vars(p.parse_args())
    mode=d.pop('mode')
    print(json.dumps((extensive if mode=='integrate' else compare)(**d),indent=2,allow_nan=False))
