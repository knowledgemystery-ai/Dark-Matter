"""Check reciprocal frozen heat-null witnesses at interleaved chart locations."""
import argparse,json
from hashlib import sha256
from pathlib import Path
import numpy as np
from scipy.special import expit
from fd_portal_nonthermal_elastic_jump import (EOS,PIN,StandardModel,CombinedExpansion,
    mchi,PositivePortal,elastic_rows,leptons)
from fd_portal_elastic_bilinear_basis import coordinate_weights


def run(eos,restart,hard,continuous,panels=128,tape=None,collocation=False):
    for p,h in ((eos,EOS),(restart,PIN)):
        if sha256(p.read_bytes()).hexdigest()!=h:
            raise ValueError("Expected exact frozen reference")
    if panels<=0:
        raise ValueError("Need a positive number of independent midpoints")
    _,T0,eta,l0,*_=json.loads(restart.read_bytes())['live'][-1]
    d=np.exp(l0)
    s=StandardModel(eos)
    chart=CombinedExpansion(s,PositivePortal((21,52,40),75.),192)
    end=np.log(s.state(T0)[2]/s.state(.0107)[2])/3
    witness=[]
    for name,path in (('piecewise_constant',hard),('bilinear',continuous)):
        b=path.read_bytes(); a=json.loads(b)
        e=np.asarray(a['edges'])
        n=len(e)-(name=='piecewise_constant')
        table=np.asarray(a['witness']).reshape(3,n,n)
        if np.any(abs(table)>1):
            raise ValueError("Witness outside one-percent box")
        witness.append((name,sha256(b).hexdigest(),e,table))
    sample=np.linspace(0,end,panels+1) if collocation else (np.arange(panels)+.5)*end/panels
    trace=[]
    rows=[[],[]]
    for x in sample:
        T,_,ell=chart.drift_chart([T0,eta,l0],x)
        D=np.exp(ell)
        acc=np.zeros(len(witness)); norms=np.zeros(len(witness))
        bins=[np.zeros_like(a[3]) for a in witness]
        for fl,m in enumerate(leptons):
            for E,W in elastic_rows(T,D,m,28,42.):
                q=np.sqrt((E-mchi)*(E+mchi))*np.exp(x)/d
                h=expit(eta-np.hypot(mchi,d*q)/d)
                keep=q<=64.
                J=W*h[:,:,None]*(1-h[:,None,:])*(keep[:,:,None]&keep[:,None,:])
                src=(J*(E[:,None,:]-E[:,:,None]))
                a=np.minimum(q[:,:,None],q[:,None,:])
                b=np.maximum(q[:,:,None],q[:,None,:])
                for k,(mode,_,edges,tab) in enumerate(witness):
                    n=tab.shape[1]
                    if mode=='piecewise_constant':
                        i=np.clip(np.searchsorted(edges,a,side='right')-1,0,n-1)
                        j=np.clip(np.searchsorted(edges,b,side='right')-1,0,n-1)
                        bins[k][fl]+=np.bincount((i*n+j).ravel(),weights=src.ravel(),minlength=n*n).reshape(n,n)
                    else:
                        i,u=coordinate_weights(a,edges)
                        j,v=coordinate_weights(b,edges)
                        for ai,z in ((i,1-u),(i+1,u)):
                            for bi,w in ((j,1-v),(j+1,v)):
                                ij=np.minimum(ai,bi)*n+np.maximum(ai,bi)
                                bins[k][fl]+=np.bincount(ij.ravel(),weights=(src*z*w).ravel(),minlength=n*n).reshape(n,n)
        for k,(_,_,_,tab) in enumerate(witness):
            acc[k]=np.sum(bins[k]*tab)*.01
            norms[k]=np.sum(abs(bins[k]))
            if tape is not None:
                rows[k].append((bins[k]/norms[k]).ravel().tolist())
        trace.append((acc/norms).tolist())
    if tape is not None:
        tape.write_text(json.dumps(dict(chart_locations=sample.tolist(),rows=rows),separators=(',',':'))+'\n')
    rates=np.asarray(trace)
    return dict(scope='Interleaved frozen local heat check; not live heat or a continuous bound.',
        panels=panels,collocation=collocation,witness_sha={k:h for k,h,_,_ in witness},modes=[a[0] for a in witness],relative_heat_trace=trace,
        maximum_absolute_fraction=np.max(abs(rates),axis=0).tolist(),rms_fraction=np.sqrt(np.mean(rates*rates,axis=0)).tolist())


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    for k in ('eos','restart','hard','continuous'):
        p.add_argument(k,type=Path)
    p.add_argument('--panels',type=int,default=128)
    p.add_argument('--tape',type=Path)
    p.add_argument('--collocation',action='store_true')
    print(json.dumps(run(**vars(p.parse_args())),indent=2,allow_nan=False))
