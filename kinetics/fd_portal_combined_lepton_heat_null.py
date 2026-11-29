"""Resolve timelike/spacelike and flavor energy traffic at the exact combined heat zero."""
import argparse
import gzip
from hashlib import sha256
import json
from pathlib import Path

import numpy as np

from boost_axis_elastic_heat_reference import integrate,leptons
from fd_portal_lepton_nullcline_cross import at_force,PositivePortal,LABEL

PIN='b01ec16d8e9f7d9d6b126ebee0d104f8679ca0ed96fe8cbdfc6a201ed60fe52a'


def run(path):
    b=path.read_bytes()
    if sha256(b).hexdigest()!=PIN:raise ArithmeticError('Admitted original directly solved combined heat nulls')
    src={(r['T_SM'],r['ratio']):r['solved'] for r in json.loads(gzip.decompress(b))['rows'] if r['ratio']!=1}
    p=PositivePortal((13,36,26),tail=65.);co=[]
    for T,R in ((.05,.8),(.05,1.2),(.3,.8),(.3,1.2),(.6882487043,.8),(.6882487043,1.2)):
        d=T*R;b=(d-T)/(d*T)
        z=src[T,R];eta=z['combined_heat_eta']
        x,err=at_force(T,d,eta,p)
        Q=x[:,1];N=x[:,0];s=x[:,2]
        compare=np.asarray([[-integrate(T,d,eta,m,n=n,cut=cut) for m in leptons] for n,cut in ((22,35.),(28,40.))])
        h=compare[0]
        if min(h*b)<=0 or min(s)<=0 or float(Q.sum())*b>=0:
            raise ArithmeticError('Passivity of elastic species and aggregate counter-gradient timelike heat')
        num=float(sum(N));q=float(sum(Q+h));gross=float(sum(x[:,7])+sum(abs(h)))
        entropy=float(sum(s+b*h));need=2*eta*num
        if abs(q)>2e-9*gross or abs(entropy/(need+b*q)-1)>2e-12 or need<=0:
            raise ArithmeticError('Original heat zero and two-layer entropy budget')
        err_el=abs(compare[1]-h)/abs(h)
        if np.max(err_el)>2e-3 or np.sum(abs(compare[1]-h))/float(np.sum(abs(h)))>1e-5:
            raise ArithmeticError(('Elastic quadrature refinement',T,R,err_el.tolist()))
        co.append(dict(T=T,ratio=R,eta=eta,lepton_labels=list(LABEL),timelike_heat=Q.tolist(),
            elastic_heat=h.tolist(),net_heat=(Q+h).tolist(),number=N.tolist(),
            independently_checked_heat_zero_relative=q/gross,total_entropy=entropy,
            chemical_entropy_supplied=need,elastic_entropy_share=float(b*sum(h)/entropy),
            across_flavor_signed_heat_fraction=float(sum(abs(Q+h))/(sum(abs(Q))+sum(abs(h)))),
            elastic_refinement_per_flavor=err_el.tolist(),signed_source_relative_check=err))
    return dict(scope='Full FD charged-lepton vacuum model, exact finite combined energy null. Neither expansion nor physical decoupling.',
                pinned_combined_roots_sha256=PIN,rows=co)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('path',type=Path)
    print(json.dumps(run(**vars(p.parse_args())),indent=2,allow_nan=False))
