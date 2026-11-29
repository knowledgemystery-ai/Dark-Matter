"""Support-only CDF and transport bounds for accepted G360 and tapered G285."""
import argparse
import json
from pathlib import Path

import numpy as np

from one_to_two_q_first_cold_refinement import adapt
from one_to_two_q_first_geometry_fixture import build
from one_to_two_q_first_receiving_flow_receipt import rd

D='2026-11-29'
R360='d7dde94c51db2b7adb4f19f7b1216607a07995a119c5f40b2d0e06732d1fe7b1'
RT='ab74dc29c55c1b656473c298f0dc788fc0016484d7f95bfaace7e195f736017b'
CUTS=(.0007,.0008637590310583944,.001,.0013,.002,.003,.1)


def shells(y,k):
    e=k.edges
    m=np.asarray(y[:k.nq])*k.phi_volume
    N=float(sum(m))
    if N<=0 or min(m)<0:
        raise ArithmeticError('Only nonnegative archived shell number measures')
    return e,np.r_[0.,np.cumsum(m/N)],N


def cdf_bounds(x,shape):
    e,c,_=shape
    a=np.searchsorted(e,x,side='right')-1
    b=np.searchsorted(e,x,side='left')
    a=np.clip(a,0,len(c)-1);b=np.clip(b,0,len(c)-1)
    return c[a],c[b]


def fractional_cdf(x,shape):
    e,c,_=shape;lo=e[:-1];hi=e[1:]
    r=np.maximum(np.minimum(hi,x)**3-lo**3,0)/(hi**3-lo**3)
    return float(np.dot(np.diff(c),r))


def gap(a,b):
    l,h=a;u,v=b
    return np.maximum(np.maximum(l-v,u-h),0.)


def wav(a,b):
    q=np.unique(np.r_[a[0],b[0]])
    left,right=q[:-1],q[1:]
    x=(left+right)/2
    A=cdf_bounds(x,a);B=cdf_bounds(x,b)
    lb=gap(A,B)
    ub=np.maximum(abs(A[0]-B[1]),abs(A[1]-B[0]))
    w=np.diff(q)
    return [float(np.dot(w,z)) for z in (lb,ub)]


def run(uniform,taper):
    r,_=rd(uniform/f'one-to-two-q-first-receiving-finer-{D}.json',R360)
    t,_=rd(taper/f'one-to-two-q-first-refined-taper-{D}.json',RT)
    a,_=rd(uniform/f'q-first-receiving-finer-{D}/s360-n16000.json.gz',r['clocks'][-1]['raw_sha256'])
    b,_=rd(taper/f'q-first-refined-taper-{D}/taper285-n16000.json.gz',t['records'][-1]['raw_sha256'])
    A=shells(a['flow']['terminal_state'],build(2,receiving_n=360))
    B=shells(b['flow']['terminal_state'],adapt(4,True,42))
    rows=[]
    for x in CUTS:
        aa=cdf_bounds(x,A);bb=cdf_bounds(x,B)
        mark=[fractional_cdf(x,v) for v in (A,B)]
        if any(not lo-2e-15<=p<=hi+2e-15 for p,(lo,hi) in zip(mark,(aa,bb),strict=True)):
            raise ArithmeticError('Fractional model CDF must be inside purely support bounds')
        rows.append(dict(q=x,uniform_bounds=list(aa),taper_bounds=list(bb),fractional_plot=mark,
                         support_only_gap=float(gap(aa,bb))))
    return dict(scope='Normalized positive shell mass only. Pointwise support CDF envelope integrated to upper/lower bounds on W1, not an assumed continuum shape.',
                exact_endpoint_receipts=[R360,RT],generated_N=[A[-1],B[-1]],
                support_only_W1_bounds=wav(A,B),cuts=rows)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('uniform',type=Path);p.add_argument('taper',type=Path)
    print(json.dumps(run(**vars(p.parse_args())),indent=2,allow_nan=False))
