"""Three matched held charts on one scalar bin in the completed high gap."""
import argparse
from fractions import Fraction as F
from hashlib import sha256
import json
from math import inf,nextafter
from pathlib import Path

import numpy as np

from early_pole_native_cold_bose_reweight import address
from early_pole_native_cold_cross_factors import CellChart,DATE,SPECS,load,read
from early_pole_native_d8_last_upper_gap_weighted import finish,weight_context
from early_pole_native_d8_last_upper_gap_canary import PLAN_SHA
from early_pole_native_d8_upper_signed_nodes import transition

OLDER='1c0088a431984f709778eee6e17e7646ad61a77eae77fe5c4e9ec91a7f301287'


def widened(lo,hi):
    return [nextafter(float(lo),-inf),nextafter(float(hi),inf)]


def contrast(a,b):
    return widened(F(b[0])-F(a[1]),F(b[1])-F(a[0]))


def direct_gross(vals):
    mass=[sum(z[j] for _,z in vals) for j in (0,1)]
    if min(mass)<=0 or any(min(v)<=0 or q<=0 for q,v in vals):
        raise ArithmeticError('Both exact positive gross measures are necessary')
    mean=[sum(q*z[j] for q,z in vals)/mass[j] for j in (0,1)]
    return mass,mean


def exact_d8(root,new,node_root,m,prior,canary):
    C,I=weight_context(root,m,prior,canary)
    meta,edges,bins,occ,_=C
    addr=address(bins,[edges[j:j+2] for j in I])
    if np.min(addr)!=np.max(addr):
        raise ArithmeticError('One exact scalar bin necessary for invariant normalized mean')
    f=F(occ[addr[0]])
    n=F(new['n'])
    vals=[]; signs=[]
    for panel in I:
        for j in range(meta['mesh'][0]):
            name=f'upper-{panel:03d}-{j:02d}.json'
            b=(node_root/f'mesh{m}'/name).read_bytes()
            if sha256(b).hexdigest()!=new['node_file_sha256'][m-1][name]:
                raise ArithmeticError('Both original complete arranged node archives are mandatory')
            t=json.loads(b)['record'];q=t['contract']['q']; w=F(t['contract']['weight'])
            A,B,D=map(F,t['angle'])
            x=w*F(q)**2/F(float(np.hypot(q,meta['scalar_mass'])))
            z=(x*A,x*B)
            vals.append((F(q),z))
            signs.append((q,n*(A+f*D)-f*B,panel,int(addr[0])))
    raw,avg=direct_gross(vals)
    orig=[float(v) for v in raw]
    x=np.asarray(new['raw_totals'][m-1])[0,:2]
    if np.max(abs(orig/x-1.))>3e-13:
        raise ArithmeticError('Exact direct first-q moment denominator must match completed original gross sums')
    scaled=[g*r for g,r in zip((1+f,f),raw,strict=True)]
    w=np.asarray(new['weighted_totals'][m-1])[0,:2]
    if max(abs(np.asarray(scaled,dtype=float)/w-1.))>3e-13:
        raise ArithmeticError('Both weighted gross sums must reclose with the same fixed scalar factors')
    return dict(positive_bin_id=int(addr[0]),constant_native_donor=str(f),raw_gross_totals=orig,
                weighted_gross_totals=list(map(float,scaled)),first_q_for_raw_and_weighted=[widened(t,t) for t in avg],
                exact_first_q=list(map(str,avg)),signed_d8_node_ledger=transition(sorted(signs)))


def run(root,node_root,previous,prior_receipt,canary_dir,canary_receipt,new_receipt,older):
    h=prior_receipt.read_bytes();c=canary_receipt.read_bytes()
    v=new_receipt.read_bytes();b=older.read_bytes()
    a,y=map(json.loads,(v,b))
    if sha256(b).hexdigest()!=OLDER or json.loads(json.dumps(finish(root,node_root,previous,prior_receipt,canary_dir,canary_receipt),allow_nan=False))!=a:
        raise ArithmeticError('The final complete D8 receipt and exact earlier references must replay first')
    if a['q']!=y['aperture'] or any(r['held_occupation']!=a['n'] for r in y['charts']):
        raise ArithmeticError('Only exact same held q scopes may compare')
    p=(root/f'early-pole-native-d8-last-upper-gap-plan-{DATE}.json').read_bytes()
    if sha256(p).hexdigest()!=PLAN_SHA:
        raise ArithmeticError('Frozen geometry changed')
    Z=json.loads(p)
    res=[]
    for m in (1,2):
        D8=exact_d8(root,a,node_root,m,sha256(h).hexdigest(),sha256(c).hexdigest())
        prior_out=[];b0=D8['positive_bin_id']
        for k,j,z in zip((2,4),Z['older_complete_archive_paths'],y['charts'],strict=True):
            a0,_=read(root/f'early-pole-cell-endpoint-fine-d{k}-x05-state-{DATE}.json.gz')
            C=CellChart(load('fine')[0],SPECS['fine'],k,a0['reference_x'])
            I=address(C.ds.ed,j[m-1]['intervals'])
            if not np.all(I==b0):
                raise ArithmeticError('All three accepted scopes must address the same single scalar bin')
            f=F(a0['endpoint_occupation'][b0])
            v0=z['by_mesh'][m-1]
            rr=np.array(v0['raw_totals'])[0,:2];ww=np.array(v0['weighted_totals'])[0,:2]
            if np.max(abs(rr*np.array([float(1+f),float(f)])/ww-1.))>3e-13:
                raise ArithmeticError('Earlier exact gross weights cannot be transferred between different scalar bins')
            prior_out.append(dict(level=k,donor=str(f),raw=rr.tolist(),weighted=ww.tolist(),mean=v0['conditional_gross_mean_q']))
        k=prior_out[-1]
        ratios={}
        for u,w in (('weighted','weighted_gross_totals'),('raw','raw_gross_totals')):
            ratios[u]=(np.array(D8[w])/np.array(k[u])).tolist()
        d=F(D8['constant_native_donor']);c4=F(k['donor'])
        donor=[float((1+d)/(1+c4)),float(d/c4)]
        if max(abs(np.array(ratios['weighted'])/np.asarray(ratios['raw'])/donor-1.))>6e-13:
            raise ArithmeticError('Expected the exact independently factored same-bin gross comparison')
        # Older mean integrals are enclosed from centered moments; the D8
        # direct q moment is exact in the archived rational sample weights.
        shape=[]
        for i in (0,1):
            row=[]
            for j in (0,1):
                ref0,ref1=[t['mean'][i][j] for t in prior_out]
                d8=D8['first_q_for_raw_and_weighted'][j]
                row.append(dict(D2=ref0,D4=ref1,D8=d8,D4_minus_D2=contrast(ref0,ref1),
                                D8_minus_D4=contrast(ref1,d8)))
            shape.append(row)
        res.append(dict(mesh=m,D8=D8,older=prior_out,D8_over_D4_gross_ratios=ratios,
                        plain_scalar_factor_D8_over_D4=donor,gross_first_q_shape_intervals=shape))
    return dict(aperture=a['q'],common_held_n=a['n'],by_mesh=res,
                process_order=['forward','inverse'],weightings=['weighted','scalar_factors_removed'],
                exact_D8_receipt_sha256=sha256(v).hexdigest(),exact_D2_D4_receipt_sha256=OLDER,
                scope='One exact q aperture and one scalar bin; weighted and raw same-shape in D8 by constant factor only. No larger range, continuum profile, causation or physical evolution.')


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    for f in ('root','node_root','previous','prior_receipt','canary_dir','canary_receipt','new_receipt','older'):
        p.add_argument(f,type=Path)
    print(json.dumps(run(**vars(p.parse_args())),indent=2,allow_nan=False))
