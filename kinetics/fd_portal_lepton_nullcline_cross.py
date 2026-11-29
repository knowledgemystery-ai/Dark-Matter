"""Resolve separate flavor currents when the summed two-bath FD current vanishes."""
import argparse
import gzip
from hashlib import sha256
from pathlib import Path
import json

import numpy as np
from scipy.special import expit

from positive_fd_portal_quadrature_reference import PositivePortal,rule,leptons

LABEL=('e','mu','tau')


def separated(p,Ts,Td,eta):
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
    out=[]
    for m in leptons:
        use=E>2*m;v=vi[use];t=1-4*m*m/E[use]**2
        b=block(Ts,0.,t,k[use],q[use])
        spin=(2/3*v*t/(3-v-t+v*t/3))[:,None]
        amp=((1+2*m*m/E[use]**2)*np.sqrt(t))[:,None]
        wgt=W[use]*amp*(g0[use]*(b@w)+spin*g2[use]*(b@w2))
        z0=wgt*base[use];j=wgt*drive[use]
        z1=wgt*mobility[use]
        e=q[use]
        out.append(np.array([j.sum(),(j*e).sum(),(j*A[use]).sum(),
                          z0.sum(),(z0*e).sum(),(z0*e*e).sum(),abs(j).sum(),(abs(j)*e).sum(),z1.sum(),(z1*e).sum(),(z1*e*e).sum()]))
    return np.asarray(out)


def at_force(Ts,Td,eta,ordered):
    r=separated(ordered,Ts,Td,eta);net=r.sum(axis=0)
    t=ordered.moments(Ts,Td,eta)
    scales=np.r_[net[6:8],t[2:6]]
    err=float(np.max(abs(net[:6]-t[:6])/np.maximum(abs(scales),1e-290)))
    beta=(Td-Ts)/(Ts*Td)
    balance=np.max(abs(r[:,2]-(2*eta*r[:,0]+beta*r[:,1]))/np.maximum(r[:,2],1e-290))
    if err>2e-13 or balance>2e-12 or np.min(r[:,2])<0:
        raise ArithmeticError('Independent total, signed and entropy ledgers')
    return r,err


def run(source):
    fine=PositivePortal((13,36,26),tail=65.)
    finer=PositivePortal((17,44,32),tail=70.)
    raw=source.read_bytes()
    pin='b01ec16d8e9f7d9d6b126ebee0d104f8679ca0ed96fe8cbdfc6a201ed60fe52a'
    if sha256(raw).hexdigest()!=pin:raise ArithmeticError('Exact archived total nullclines')
    saved=json.loads(gzip.decompress(raw))
    states={(r['T_SM'],r['ratio']):r['solved'] for r in saved['rows'] if r['ratio']!=1.}
    equilibrium=[]
    for T in (.05,.3,.6882487043,1.5):
        r,_=at_force(T,T,0.,fine)
        a=r[:,3];t=a/a.sum();mean=r[:,4]/a
        v=r[:,5]/a-mean**2;m=t@mean
        within=float(t@v);between=float(t@((mean-m)**2))
        exact=float(r[:,5].sum()/a.sum()-m*m)
        if min(v)<0 or abs((within+between)/exact-1)>3e-13:raise ArithmeticError('Energy variance law')
        equilibrium.append(dict(T=T,weight_share=t.tolist(),mean_energy=mean.tolist(),variance=v.tolist(),
                                within_variance=within,between_variance=between,
                                flavor_share_of_number_heat_tangent_separation=between/exact,
                                tangent_gap=(within+between)/(2*T*m)))
    out=[]
    for T,ratio in ((.05,.8),(.05,1.2),(.3,.8),(.3,1.2),(.6882487043,.8),(.6882487043,1.2)):
        Tm=T*ratio
        beta=(Tm-T)/(Tm*T)
        hist=states[T,ratio]
        aggregate=[hist['number_eta'],hist['heat_eta']]
        witness=[]
        for kind,eta in enumerate(aggregate):
            x,err=at_force(T,Tm,eta,fine)
            y,ec=at_force(T,Tm,eta,finer)
            diff=abs(x[:,:2]-y[:,:2])/np.maximum(x[:,6:8],1e-290)
            if abs(x[:,kind].sum())>5e-10*x[:,6+kind].sum():
                raise ArithmeticError('Original aggregate null must independently reclose')
            if np.max(diff)>2e-3 or np.max(abs(x[:,:2]-y[:,:2]).sum(axis=0)/x[:,6:8].sum(axis=0))>3e-6:
                raise ArithmeticError(('Flavor quadrature precision',T,ratio,kind,diff.tolist()))
            S=x[:,8];W=float(S.sum());m=x[:,9]/S
            v=x[:,10]/S-m*m;mean=float(S@m/W)
            within=float(S@v);between=float(S@((m-mean)**2));total_variance=within+between
            F,Q=x[:,:2].sum(axis=0)
            # Directly evaluated finite mobility representation, not an equilibrium expansion.
            f=2*eta*x[:,8]+beta*x[:,9]
            q=2*eta*x[:,9]+beta*x[:,10]
            fidelity=max(np.max(abs(f-x[:,0])/x[:,6]),np.max(abs(q-x[:,1])/x[:,7]))
            reduced=(beta*total_variance if kind==0 else -beta*total_variance/mean)
            measured=(Q if kind==0 else F)
            if min(v)<0 or fidelity>1e-12 or abs(reduced/measured-1)>2e-8:
                raise ArithmeticError('Exact finite conditional moment and total law of variance')
            witness.append(dict(kind=['number_null','heat_null'][kind],eta=eta,
                number_rate=x[:,0].tolist(),heat_rate=x[:,1].tolist(),entropy=x[:,2].tolist(),
                unsigned_number=x[:,6].tolist(),unsigned_heat=x[:,7].tolist(),
                independent_sum_check=max(err,ec),refinement_by_flavor_relative_to_unsigned=diff.tolist(),
                absolute_flavor_net_fraction_of_unsigned=float(np.sum(abs(x[:,kind]))/np.sum(x[:,6+kind])),
                effective_weights=S.tolist(),effective_means=m.tolist(),within_variance=within,
                between_variance=between,between_fraction=between/total_variance,
                other_current_exact_finite_prediction=reduced,other_current_direct=measured))
        out.append(dict(T_visible=T,ratio=ratio,total_eta_roots=aggregate,samples=witness))
    return dict(scope='Timelike charged-lepton vector portal only, full FD factors, no elastic or hadronic species and no cosmology.',
                exact_combined_null_sha256=pin,flavor_labels=list(LABEL),equilibrium=equilibrium,finite=out)


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('source',type=Path)
    print(json.dumps(run(**vars(p.parse_args())),indent=2,allow_nan=False))
