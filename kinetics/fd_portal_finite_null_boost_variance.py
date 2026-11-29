"""Decompose the finite conditional portal moments at fixed invariant pair energy."""
import argparse
import gzip
from hashlib import sha256
import json
from pathlib import Path

import numpy as np
from scipy.special import expit

from fd_portal_lepton_nullcline_cross import at_force,PositivePortal,rule,leptons
from timelike_portal_onsager_coverage_reference import V,width

PIN='b01ec16d8e9f7d9d6b126ebee0d104f8679ca0ed96fe8cbdfc6a201ed60fe52a'


def slices(p,Ts,Td,eta):
    E,q,k,W,vi=p.geometry(max(Ts,Td))
    z,w=rule(p.orders[2]);z=(z+1)/2;w=w/2
    w2=w*(3*z*z-1)/2
    def block(t,m,v,k,q):
        a=q[:,:,None]/(2*t)-m
        b=k[:,:,None]*np.sqrt(v)[:,None,None]*z/(2*t)
        return expit(a+b)*expit(a-b)
    g=block(Td,eta,vi,k,q);g0=g@w;g2=g@w2
    beta=(Td-Ts)/(Ts*Td)
    A=2*eta+beta*q
    drive=np.exp(np.maximum(-q/Ts,2*eta-q/Td))*np.sign(A)*(-np.expm1(-abs(A)))
    base=np.exp(-q/Ts)
    aw=np.abs(A)
    slope=np.divide(-np.expm1(-aw),aw,out=np.ones_like(aw),where=aw>0)
    mobility=np.exp(np.maximum(-q/Ts,2*eta-q/Td))*slope
    out=np.zeros((3,len(E),3))
    for i,m in enumerate(leptons):
        use=E>2*m;v=vi[use];t=1-4*m*m/E[use]**2
        b=block(Ts,0.,t,k[use],q[use])
        spin=(2/3*v*t/(3-v-t+v*t/3))[:,None]
        amp=((1+2*m*m/E[use]**2)*np.sqrt(t))[:,None]
        wgt=W[use]*amp*(g0[use]*(b@w)+spin*g2[use]*(b@w2))
        z0=wgt*base[use];j=wgt*drive[use]
        z1=wgt*mobility[use]
        e=q[use]
        out[i,use]=np.stack((z1.sum(axis=1),(z1*e).sum(axis=1),(z1*e*e).sum(axis=1)),axis=1)
    return E,out


def reduce(p,T,R,eta,kind):
    D=T*R;b=(D-T)/(T*D);E,M=slices(p,T,D,eta)
    x,_=at_force(T,D,eta,p); direct=float(x[:,kind^1].sum())
    if np.max(abs(M.sum(axis=1)/x[:,8:11]-1))>2e-12:
        raise ArithmeticError('Same original finite event weights by flavor')
    m=M.sum(axis=0);w=m[:,0];q=m[:,1]/w
    W=float(w.sum());mean=float(m[:,1].sum()/W)
    var=float(m[:,2].sum()-W*mean*mean)
    within=m[:,2]-w*q*q
    between=w*(q-mean)**2
    if min(within)<-1e-10*var or abs((within+between).sum()/var-1)>1e-10:
        raise ArithmeticError('Positive conditional variance and exact total law')
    pred=b*var if kind==0 else -b*var/mean
    if abs(pred/direct-1)>2e-8:raise ArithmeticError('Direct current at archived null')
    pole=abs(E-V)<=100*width
    # Conditional variation across boost magnitudes at each fixed invariant energy.
    wb=float(within.sum());bv=float(between.sum())
    return dict(eta=eta,weight=W,mean_lab_E=mean,variance_unnormalized=var,
                fixed_invariant_within_fraction=wb/var,
                between_invariant_mean_fraction=bv/var,
                pole_weight_fraction=float(w[pole].sum()/W),
                pole_fixed_invariant_within_fraction=float(within[pole].sum()/var),
                direct_nonzero_current=direct,finite_variance_prediction=pred)


def run(path):
    b=path.read_bytes()
    if sha256(b).hexdigest()!=PIN:raise ArithmeticError('Use exact resolved finite nulls')
    rows={(s['T_SM'],s['ratio']):s['solved'] for s in json.loads(gzip.decompress(b))['rows'] if s['ratio']!=1}
    out=[]
    p=PositivePortal((13,36,26),tail=65.);g=PositivePortal((17,44,32),tail=70.)
    for T,R in ((.05,.8),(.05,1.2),(.3,.8),(.3,1.2),(.6882487043,.8),(.6882487043,1.2)):
        s=rows[T,R];obs=[]
        for key,mode in (('number_eta',0),('heat_eta',1)):
            a=reduce(p,T,R,s[key],mode);b=reduce(g,T,R,s[key],mode)
            e=max(abs(a[q]-b[q]) for q in ('fixed_invariant_within_fraction','pole_fixed_invariant_within_fraction'))
            if e>2e-6:raise ArithmeticError('Refined positive rules differ in variance split')
            obs.append(dict(root=key,max_observed_refinement_fraction_difference=e,**a))
        out.append(dict(T=T,ratio=R,roots=obs))
    return dict(scope='Finite charged-lepton timelike FD nulls, positive lab-energy variance conditioned on invariant energy, no physical cosmology.',
                exact_nulls_sha256=PIN,cases=out)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('path',type=Path)
    print(json.dumps(run(**vars(p.parse_args())),indent=2,allow_nan=False))
