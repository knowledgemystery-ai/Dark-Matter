"""Resolve pair/elastic crossed feedback on the fixed FD late chart."""
import argparse
from hashlib import sha256
import json
from pathlib import Path

import numpy as np
from scipy.special import expit,roots_legendre

from boost_axis_elastic_heat_reference import leptons
from fd_number_heat_state_reference import evaluate
from fd_portal_combined_entropy_split_expansion import CombinedExpansion
from fd_portal_fixed_chart_pair_feedback import GAUSS,PAIR_PIN
from fd_portal_lepton_nullcline_cross import PositivePortal
from fd_portal_pair_feedback_direct_tangent import response as pair_response
from fd_portal_pair_projection_core import project
from fd_portal_pair_projection_probe import event_arrays
from fd_portal_qcd_window_switch_off import EOS
from fd_portal_redshifted_shape_vs_fd import PIN
from fd_portal_tabulated_entropy_split_expansion import hubble
from sm_dark_entropy_exchange_reference import StandardModel
from timelike_portal_onsager_coverage_reference import V as mediator,mchi,gprod

ELASTIC_PIN='5b47d453cbd8c6d335bdf86c7902daa40c75b83c5a898228cc00d1fe6f623784'


def _retained_polar_fraction(center, spread, upper):
    """Fraction of [-1, 1] below the same kinematic ceiling on each leg."""
    positive=spread>0.
    return np.clip(np.divide(upper-center+spread,2*spread,
                           out=(center<=upper).astype(float),where=positive),0.,1.)


def elastic_rows(T,D,flavor,n,cut,*,visible_classical=False,energy_ceiling=None):
    """Yield exact incoming/outgoing dark energies and positive visible half weights."""
    if energy_ceiling is not None and (not np.isfinite(energy_ceiling) or energy_ceiling<=mchi):
        raise ValueError("Require a finite dark elastic ceiling above mass")
    M,u0=mchi/T,flavor/T
    r,w=roots_legendre(n)
    z=(1+r)*np.sqrt(cut*max(1.,D/T))/2
    dz=w*np.sqrt(cut*max(1.,D/T))*z
    ss=np.sqrt(1-r*r)
    phi=(np.arange(2*n)+.5)*np.pi/n
    angle=r[:,None,None]*r[None,:,None]+ss[:,None,None]*ss[None,:,None]*np.cos(phi)
    omega=w[:,None]*w[None,:]
    g=gprod/mediator**2
    pref=T**8*16/(256*np.pi**5)
    for u,d_u in zip(M+u0+z*z,dz,strict=True):
        s=u*u
        p2=((u-M-u0)*(u+M+u0)*(u-M+u0)*(u+M-u0))/(4*s)
        t=-2*p2*(1-angle)
        t0=s-M*M-u0*u0
        spin=2*g*g*(t0*t0+(t0+t)**2+2*(M*M+u0*u0)*t)/(1-t/(mediator/T)**2)**2
        am=spin.mean(axis=2)*omega
        L=u+z*z
        P=np.sqrt((L-u)*(L+u))
        E=(L[:,None]*(s+M*M-u0*u0)/(2*u)+P[:,None]*np.sqrt(p2)*r)/u
        offset=E-L[:,None]
        if visible_classical:
            W=pref*(d_u*dz*P*p2/u)[:,None,None]*am*np.exp(offset)[:,:,None]
        else:
            v=expit(offset)
            W=pref*(d_u*dz*P*p2/u)[:,None,None]*am*v[:,:,None]*(1-v)[:,None,:]
        if energy_ceiling is not None:
            center=L*(s+M*M-u0*u0)/(2*u*u)
            spread=P*np.sqrt(p2)/u
            fraction=_retained_polar_fraction(center,spread,energy_ceiling/T)
            W[fraction==0.]=0.
            for j in np.flatnonzero((fraction>0.)&(fraction<1.)):
                frac=fraction[j]
                rr=frac*(r+1.)-1.
                st=np.sqrt(np.maximum(0.,1.-rr*rr))
                c=rr[:,None,None]*rr[None,:,None]+st[:,None,None]*st[None,:,None]*np.cos(phi)
                tt=-2*p2*(1-c)
                numerator=2*g*g*(t0*t0+(t0+tt)**2+2*(M*M+u0*u0)*tt)
                mat=(numerator/(1-tt/(mediator/T)**2)**2).mean(axis=2)*omega
                E[j]=center[j]+spread[j]*rr
                o=E[j]-L[j]
                if visible_classical:
                    vis=np.exp(o)[:,None]
                else:
                    v=expit(o)
                    vis=v[:,None]*(1.-v)[None,:]
                W[j]=pref*(d_u*dz[j]*P[j]*p2/u)*frac*frac*mat*vis
        if np.any(W<0):
            raise ArithmeticError('Visible-phase directed weights must stay positive')
        yield E*T,W


def redistrib(rate):
    """Return outgoing minus incoming incidence without subtracting event counts."""
    return rate.sum(axis=-2)-rate.sum(axis=-1)


def elastic_response(f,g,W):
    return W*(g[..., :,None]*(1-f[...,None,:])-f[..., :,None]*g[...,None,:])


def run(eos,restart,pair,elastic,radial=256,segments=24,mesh=22,cut=35.,fine_pair=False,audit=False):
    for path,pin in ((eos,EOS),(restart,PIN),(pair,PAIR_PIN),(elastic,ELASTIC_PIN)):
        if sha256(path.read_bytes()).hexdigest()!=pin:
            raise ValueError('Require exact pinned inputs')
    x0,T0,e0,l0,*_=json.loads(restart.read_bytes())['live'][-1]
    sm=StandardModel(eos)
    orders,pt,nodes=((21,52,40),75.,192) if fine_pair else ((17,44,32),70.,168)
    portal=PositivePortal(orders,tail=pt)
    c=CombinedExpansion(sm,portal,nodes)
    stop=np.log(sm.state(T0)[2]/sm.state(.0107)[2])/3
    D0=np.exp(l0)
    n0=evaluate(.9,0.,nodes=168)['n']
    scale=np.exp(3*x0)/n0
    q=3*np.sinh(np.linspace(0,np.arcsinh(64/3),radial+1))
    edges=np.r_[0.,(q[:-1]+q[1:])/2,64.]
    vol=2*D0**3/(3*np.pi**2)*np.diff(edges**3)
    x=np.linspace(0.,stop,segments+1)

    def kine(q):
        p=D0*q*np.exp(-stop)
        return p*p/(np.hypot(p,mchi)+mchi)

    def weights(q):
        return np.stack((np.ones_like(q),kine(q),
                         kine(q)*expit(np.log(np.maximum(q,1e-200)/32.)/.18)),axis=-1)

    coord=kine(q)

    def occ(q):
        return expit(e0-np.hypot(mchi,D0*q)/D0)

    def chart(dx):
        T,e,l=c.drift_chart([T0,e0,l0],dx)
        H=hubble(sm.state(T)[0],c.bath([e,l])['rho'])
        return T,np.exp(l),np.exp(3*dx)/H

    def mapq(E,dx):
        return np.sqrt(np.maximum((E-mchi)*(E+mchi),0.))*np.exp(dx)/D0

    def pair_rows(dx,T,D,co):
        a,b,p,r=event_arrays(portal,T,D)
        return mapq(a,dx),mapq(b,dx),p*co,r*co

    def elast_rows(dx,T,D,co):
        for m in leptons:
            for E,W in elastic_rows(T,D,m,mesh,cut):
                yield mapq(E,dx),W*co

    def deposit(Q,weight):
        keep,idx,w=project(kine(Q),coord)
        res=np.zeros_like(q)
        for i,l in zip(idx,w,strict=True):
            res+=np.bincount(i.ravel(),weights=(weight*l*keep).ravel(),minlength=len(q))
        return res

    max_count=0.
    def anchor(dx):
        nonlocal max_count
        T,D,co=chart(dx)
        a,b,p,r=pair_rows(dx,T,D,co)
        fa,fb=occ(a),occ(b)
        keep=(a<=64.)&(b<=64.)
        w=(p*(1-fa)*(1-fb)-r*fa*fb)*keep
        pair_cell=deposit(a,w)+deposit(b,w)
        r0=np.zeros_like(q); gross=0.
        for Q,W in elast_rows(dx,T,D,co):
            f=occ(Q)
            mark=Q<=64.
            E=W*f[:,:,None]*(1-f[:,None,:])*(mark[:,:,None]&mark[:,None,:])
            r0+=deposit(Q,redistrib(E))
            gross+=E.sum()
        max_count=max(max_count,float(abs(r0.sum())/gross))
        return np.stack((pair_cell,r0))/vol

    def probe(dx,g):
        T,D,co=chart(dx)
        a,b,p,r=pair_rows(dx,T,D,co)
        fa,fb=occ(a),occ(b)
        primary=np.array([p*(1-fa)*(1-fb),r*fa*fb])
        keep=(a<=64.)&(b<=64.)
        wk=weights(a)+weights(b)
        p_base=np.sum((primary[0]-primary[1])[:,None]*wk,axis=0)
        effects=np.zeros((2,2,3))
        for i,gi in enumerate(g):
            ga,gb=np.interp(kine(a),coord,gi),np.interp(kine(b),coord,gi)
            effects[0,i]=(pair_response(p,r,fa,fb,ga,gb).sum(axis=0)*keep)@wk
        e_base=np.zeros(3); gross=0.; outside=0.; elastic_norm=0.
        tags=np.zeros((2,2))
        for Q,W in elast_rows(dx,T,D,co):
            f=occ(Q)
            mark=Q<=64.
            mask=mark[:,:,None]&mark[:,None,:]
            base=W*f[:,:,None]*(1-f[:,None,:])
            wk=weights(Q)
            e_base+=np.einsum('ij,ijk->k',redistrib(base),wk,optimize=True)
            gross+=base.sum()
            outside+=base[~mask].sum()
            for i,gi in enumerate(g):
                gv=np.interp(kine(Q).ravel(),coord,gi).reshape(Q.shape)
                d=elastic_response(f,gv,W)*mask
                effects[1,i]+=np.einsum('ij,ijk->k',redistrib(d),wk,optimize=True)
                elastic_norm+=float(np.sum(abs(d)))
                if audit and i==0:
                    warm=wk[:,:,2]
                    change=warm[:,None,:]-warm[:,:,None]
                    falls=change<0.
                    for j,dj in enumerate((W*gv[:,:,None]*(1-f[:,None,:]),
                                           -W*f[:,:,None]*gv[:,None,:])):
                        work=dj*mask*change
                        tags[j]+=np.array([work[falls].sum(),work[~falls].sum()])
        return effects,np.stack((p_base,e_base)),gross,outside,elastic_norm,tags

    acc=np.zeros((2,2,3)); baseline=np.zeros((2,3))
    activity=0.; excluded=0.; tangent_scale=0.
    reduced_audit=np.zeros((2,2)); first_half=0.
    history=np.zeros((2,len(q)))
    l=anchor(0.)
    for a,b in zip(x[:-1],x[1:],strict=True):
        h=b-a; r=anchor(b)
        for t in GAUSS:
            g=history+h*(l*t+(r-l)*(t*t/2))
            z,g0,act,exc,ds,tags=probe(a+h*t,g)
            acc+=h/2*z
            if audit:
                reduced_audit+=h/2*tags
                if a+h*t<stop/2:
                    first_half+=h/2*z[1,0,2]
            baseline+=h/2*g0
            activity+=h/2*act
            excluded+=h/2*exc
            tangent_scale+=h/2*ds
        history+=h*(l+r)/2
        l=r
    if max_count>2e-12 or np.max(abs(acc[1,:,0]))/tangent_scale>2e-12:
        raise ArithmeticError('Elastic same-particle transfer must conserve count')
    pair_ref=np.asarray(json.loads(pair.read_bytes())['net'])
    er=json.loads(elastic.read_bytes())
    e_ref=np.asarray(er['spectrum_net_per_original_count'])
    target=np.array([pair_ref[:,0].sum(),pair_ref[:,1].sum(),pair_ref[-1,1]])
    elastic_target=np.array([e_ref[:,1].sum(),e_ref[-1,1]])
    out=dict(
      scope='Leading Pauli feedback only, fixed visible/EOS/H chart, exact original moments at evaluation, projected first-order histories.',
      radial=radial,segments=segments,event_orders=list(orders),elastic_order=mesh,elastic_cut=cut,
      operators=['pair','elastic'],history=['pair','elastic'],moments=['number','endpoint kinetic','smooth q>32 endpoint kinetic'],
      first_order_per_original_count=(scale*baseline).tolist(),tangent_per_original_count=(scale*acc).tolist(),
      tangent_relative_per_pair_linear=(acc/baseline[0]).tolist(),
      elastic_activity_per_original_count=scale*activity,elastic_activity_outside_fraction=excluded/activity,
      archive_pair_relative_residual=(baseline[0]*scale/target-1).tolist(),
      archive_elastic_relative_residual=(baseline[1,1:]*scale/elastic_target-1).tolist(),
      archive_elastic_activity_relative_residual=activity*scale/er['activity_per_original_count']-1.,
      max_elastic_anchor_number_defect_per_activity=max_count,
      elastic_tangent_number_defect_per_absolute_activity=float(np.max(abs(acc[1,:,0]))/tangent_scale))
    if audit:
        err=abs(reduced_audit.sum()/acc[1,0,2]-1)
        if err>2e-11:
            raise ArithmeticError('Warm elastic mixed analytic term sum failed')
        out['elastic_response_to_pair_q_gt_32_audit']=dict(
            occupation_tags=['changed incoming occupation','changed outgoing blocking'],
            endpoint_kinetic_window_change_tags=['falls','nondecreasing'],
            signed_term_per_original_count=(scale*reduced_audit).tolist(),
            term_over_total= (reduced_audit/acc[1,0,2]).tolist(),
            same_term_reclosure=float(err),first_log_a_half_fraction=float(first_half/acc[1,0,2]))
    return out


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    for k in ('eos','restart','pair','elastic'):
        p.add_argument(k,type=Path)
    p.add_argument('--radial',type=int,default=256)
    p.add_argument('--segments',type=int,default=24)
    p.add_argument('--mesh',type=int,default=22)
    p.add_argument('--cut',type=float,default=35.)
    p.add_argument('--fine-pair',action='store_true')
    p.add_argument('--audit',action='store_true')
    print(json.dumps(run(**vars(p.parse_args())),indent=2,allow_nan=False))
