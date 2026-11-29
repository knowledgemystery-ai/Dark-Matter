"""Compare exact elastic observable jumps with local first/second-order generators."""
import argparse,json
from hashlib import sha256
from pathlib import Path
import numpy as np
from scipy.integrate import simpson
from scipy.special import expit
from fd_portal_finite_nonthermal_bath import (EOS,PIN,StandardModel,CombinedExpansion,
    free_background,hubble,mchi,PositivePortal)
from fd_portal_pair_elastic_mixed_tangent import elastic_rows,leptons


def weights(q, momentum_scale, mass=mchi, width=.18):
    p=momentum_scale*q
    E=np.hypot(mass,p)
    K=p*p/(E+mass)
    dK=momentum_scale*momentum_scale*q/E
    ddK=momentum_scale*momentum_scale*mass*mass/E**3
    qsafe=np.maximum(q,1e-120)
    f=expit(np.log(qsafe/32.)/width)
    df=f*(1-f)/(width*qsafe)
    ddf=f*(1-f)*((1-2*f)/width-1)/(width*qsafe**2)
    return np.stack((K,f*K),axis=-1),np.stack((dK,df*K+f*dK),axis=-1),np.stack((ddK,ddf*K+2*df*dK+f*ddK),axis=-1)


def run(eos,restart,segments):
    for path,expected in ((eos,EOS),(restart,PIN)):
        if sha256(path.read_bytes()).hexdigest()!=expected:
            raise ValueError('Use exact frozen-chart inputs')
    if segments<2 or segments%2:
        raise ValueError('Require an even time panel count')
    _,T0,eta,l0,*_=json.loads(restart.read_bytes())['live'][-1]
    d=np.exp(l0)
    s=StandardModel(eos)
    chart=CombinedExpansion(s,PositivePortal((21,52,40),75.),192)
    end=np.log(s.state(T0)[2]/s.state(.0107)[2])/3
    pref=d*np.exp(-end)
    steps=np.linspace(0,end,segments+1)
    rows=[]
    cutoffs=(.05,.1,.25,.5)
    hybrid_rows=[]
    coordinate_rows=[]
    for x in steps:
        T,_,ell=chart.drift_chart([T0,eta,l0],x)
        D=np.exp(ell)
        H=hubble(s.state(T)[0],free_background(x,d,eta,168,96.)[1])
        out=np.zeros((8,2))
        Hout=np.zeros((len(cutoffs),3,2))
        Cmom=np.zeros((2,2))
        for m in leptons:
            for E,W in elastic_rows(T,D,m,28,42.):
                q=np.sqrt((E-mchi)*(E+mchi))*np.exp(x)/d
                h=expit(eta-np.hypot(mchi,d*q)/d)
                valid=q<=64.
                J=W*h[:,:,None]*(1-h[:,None,:])*(valid[:,:,None]&valid[:,None,:])
                U,V,curvature=weights(q,pref)
                q_in=q[:,:,None]
                q_out=q[:,None,:]
                jump=q_out-q_in
                exact=U[:,None,:,:]-U[:,:,None,:]
                first=V[:,:,None,:]*jump[...,None]
                second=first+.5*curvature[:,:,None,:]*jump[...,None]**2
                midpoint=weights((q_in+q_out)/2,pref)[1]*jump[...,None]
                # Change the Taylor coordinate without changing J or q.
                log_jump=np.log(q_out)-np.log(q_in)
                q0=q_in[...,None]
                log_second=(V[:,:,None,:]*q0*log_jump[...,None] +
                    .5*(curvature[:,:,None,:]*q0*q0+V[:,:,None,:]*q0)*log_jump[...,None]**2)
                h_first=V[:,:,None,0]
                h_second=curvature[:,:,None,0]
                ratio=V[:,:,None,:]/h_first[...,None]
                second_chain=(curvature[:,:,None,:]*h_first[...,None]-V[:,:,None,:]*h_second[...,None])/(h_first[...,None]**3)
                h_jump=exact[...,0]
                kine_second=ratio*h_jump[...,None]+.5*second_chain*h_jump[...,None]**2
                absolute=np.abs(exact)
                sl=J[...,None]
                for i,mom in enumerate((log_second,kine_second)):
                    Cmom[i]+=np.sum(sl*mom,axis=(0,1,2))
                for i,xw in enumerate((exact,absolute,first,second,midpoint)):
                    out[i]+=np.sum(sl*xw,axis=(0,1,2))
                rel=np.abs(jump)/np.maximum(q_in,1.)
                symmetric_relative=np.abs(jump)/np.maximum(np.minimum(q_in,q_out),1.)
                for i,c in enumerate(cutoffs):
                    use=(symmetric_relative<=c)[...,None]
                    for j,k in enumerate(((second-exact)*use,np.abs(second-exact)*use,absolute*use)):
                        Hout[i,j]+=np.sum(sl*k,axis=(0,1,2))
                for i,c in enumerate((.25,.5,1.),5):
                    out[i]+=np.sum(sl*absolute*(rel>c)[...,None],axis=(0,1,2))
        rows.append(out*np.exp(3*x)/H)
        hybrid_rows.append(Hout*np.exp(3*x)/H)
        coordinate_rows.append(Cmom*np.exp(3*x)/H)
    M=simpson(np.asarray(rows),x=steps,axis=0)
    hy=simpson(np.asarray(hybrid_rows),x=steps,axis=0)
    Cm=simpson(np.asarray(coordinate_rows),x=steps,axis=0)
    return dict(scope='Frozen charged-lepton vacuum elastic kernel; test a local Taylor generator, not an alternate evolved solution.',
        segments=segments,labels=['exact','absolute_activity','drift','drift_and_diffusion','midpoint_derivative',
                                    'abs_activity_jump_gt_0.25','abs_activity_jump_gt_0.5','abs_activity_jump_gt_1'],
        columns=['endpoint kinetic','smooth warm kinetic'],
        moments=M.tolist(), Taylor_error_over_signed=((M[2:5]-M[0])/M[0]).tolist(),
        Taylor_error_over_absolute_activity=((M[2:5]-M[0])/M[1]).tolist(),
        activity_fraction_above_cut=(M[5:]/M[1]).tolist(),
        alternative_coords=['log(q)','endpoint kinetic'],coordinate_taylor_error_over_signed=((Cm-M[0])/M[0]).tolist(),
        symmetric_hybrid_cuts=list(cutoffs),hybrid_signed_error_over_signed=(hy[:,0]/M[0]).tolist(),
        hybrid_abs_error_over_abs_activity=(hy[:,1]/M[1]).tolist(),hybrid_local_activity_share=(hy[:,2]/M[1]).tolist())


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('eos',type=Path)
    p.add_argument('restart',type=Path)
    p.add_argument('--segments',type=int,default=32)
    print(json.dumps(run(**vars(p.parse_args())),indent=2,allow_nan=False))
