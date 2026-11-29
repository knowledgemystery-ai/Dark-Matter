"""Exact finite entropy into mean chemistry, flavor redistribution and within-flavor heat."""
import argparse
import gzip
from hashlib import sha256
import json
from pathlib import Path

import numpy as np

from fd_portal_lepton_nullcline_cross import at_force,PositivePortal
from boost_axis_elastic_heat_reference import integrate,leptons

PIN='b01ec16d8e9f7d9d6b126ebee0d104f8679ca0ed96fe8cbdfc6a201ed60fe52a'


def partition(T,ratio,eta,add_elastic,p):
    d=T*ratio;b=(d-T)/(d*T);x,err=at_force(T,d,eta,p)
    F=x[:,0];m=x[:,8];q=x[:,9]/m;v=x[:,10]/m-q*q
    tot=float(np.sum(F));mass=float(np.sum(m))
    chem=tot*tot/mass;contrast=F-m*(tot/mass)
    redistribute=float(np.sum(contrast*contrast/m))
    within=float(b*b*(m@v))
    el=np.array([-integrate(T,d,eta,k,n=22,cut=35.) for k in leptons]) if add_elastic else np.zeros(3)
    elastic=float(b*el.sum())
    J=float(x[:,2].sum()+elastic);P=chem+redistribute+within+elastic
    Q=float((x[:,1]+el).sum())
    by_flavor=m*((F/m)**2+b*b*v)
    if (any(u<0 for u in (chem,redistribute,within,elastic))
        or abs(P/J-1)>2e-10 or abs((2*eta*tot+b*Q)/J-1)>2e-10
        or np.max(abs(by_flavor/x[:,2]-1))>3e-10):
        raise ArithmeticError('Independent positive entropy identity per channel and total')
    return dict(eta=eta,total_number_rate=tot,total_heat_rate=Q,total_entropy=J,
                absolute_components=[chem,redistribute,within,elastic],
                fractions=[chem/J,redistribute/J,within/J,elastic/J],
                lower_bound_flux_only=chem+redistribute,
                flux_lower_bound_fraction_of_entropy=(chem+redistribute)/J,
                partition_relative_residual=P/J-1,independent_portal_error=err)


def run(source):
    b=source.read_bytes()
    if sha256(b).hexdigest()!=PIN:raise ArithmeticError('Use exact original finite roots')
    p=PositivePortal((13,36,26),tail=65.);out=[]
    cases=((.05,.8),(.05,1.2),(.3,.8),(.3,1.2),(.6882487043,.8),(.6882487043,1.2))
    for row in json.loads(gzip.decompress(b))['rows']:
        T=row['T_SM'];r=row['ratio']
        if (T,r) not in cases:continue
        q=row['solved'];use=[]
        for k in ('number_eta','heat_eta','combined_heat_eta'):
            w=partition(T,r,q[k],k=='combined_heat_eta',p)
            if k=='number_eta' and w['fractions'][0]>2e-20:
                raise ArithmeticError('A number zero must leave no net chemical component')
            use.append(dict(kind=k,**w))
        out.append(dict(T=T,ratio=r,roots=use))
    return dict(scope='Laboratory full-FD charged-lepton portal with or without direct elastic channels. Exact entropy at fixed finite force.',
                archived_nulls_sha256=PIN,components=['bulk_number','flavor_number_redistribution','within_flavor_heat','elastic_heat'],states=out)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('source',type=Path)
    print(json.dumps(run(**vars(p.parse_args())),indent=2,allow_nan=False))
