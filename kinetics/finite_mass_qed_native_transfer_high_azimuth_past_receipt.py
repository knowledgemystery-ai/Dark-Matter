"""Audit separately changing azimuth and scalar-q order on one pre-crossing panel."""
import argparse
import hashlib
import json
from pathlib import Path

import numpy as np
from scipy.special import roots_legendre

from finite_mass_qed_native_scalar_bridge_receipt import read
from finite_mass_qed_native_transfer_axis_probe import setup
from finite_mass_qed_native_transfer_azimuth_bound import run as angle_budget
import finite_mass_qed_native_transfer_high_azimuth_past_panel as panel

LIMIT=3e-5


def array(root,path,n,info):
    x=json.loads(path.read_bytes())
    required=dict(panel=panel.PANEL,span=info['limits'],omega=info['omega'],k=info['k'],mass=info['mass'],
                  order=[n,8,8,panel.AZIMUTH],previous_rejected_archives_sha256=info['archive_sha256'],
                  source_sha256=hashlib.sha256(Path(panel.__file__).read_bytes()).hexdigest())
    if any(x[k]!=v for k,v in required.items()):
        raise ArithmeticError('The original frozen panel context changed')
    nodes=x['node_terms']
    a,b=info['limits']
    q,w=roots_legendre(n)
    want=(a+b)/2+(b-a)*q/2
    weight=(b-a)*w/2
    if (len(nodes)!=n or not np.array_equal([r['q'] for r in nodes],want) or
        not np.array_equal([r['q_weight'] for r in nodes],weight) or len(set(r['scalar_shell'] for r in nodes))!=1):
        raise ArithmeticError('Wrong scalar-q support or weights')
    S=np.asarray([r['q_node_coefficients'] for r in nodes])
    m=info['mass']
    if (S.shape!=(n,3,3) or not np.isfinite(S).all() or np.any(S[:,:,:2]<=0) or
        np.max(abs(S[:,:,0]-S[:,:,1]-S[:,:,2])/S[:,:,0])>5e-13 or
        np.max(abs((m*S[:,0]+S[:,2])/S[:,1]-1.))>5e-13):
        raise ArithmeticError('Could not independently close the integrated q ledgers')
    T=S.sum(axis=0)
    Y=(info['omega']-m)*T[0]-T[2]
    if (not np.array_equal(T,x['number_scalar_and_centered_coefficients']) or
        not np.array_equal(Y,x['charged_energy_coefficients'])):
        raise ArithmeticError('Stored node and integrated panel ledgers disagree')
    return x,T,Y


def run(root, paths):
    if len(paths)!=2:
        raise ArithmeticError('Both original target orders required')
    info,_,_=setup(root,panel.PANEL)
    f=read(root/'fine-transfer-bridge-1.jsonl.gz')[panel.PANEL]
    if f['panel']!=panel.PANEL or f['limits']!=info['limits'] or f['mesh']!=[4,8,8,18]:
        raise ArithmeticError('Original complete medium ledger is not an identical q4/8/8 base')
    B=np.asarray(f['number_scalar_energy_and_centered_coefficients'])
    C=(info['omega']-info['mass'])*B[0]-B[2]
    rows=[array(root,p,n,info) for p,n in zip(paths,(4,6),strict=True)]
    if (rows[0][0]['scalar_occupation']!=rows[1][0]['scalar_occupation'] or
        rows[0][0]['node_terms'][0]['scalar_shell']!=rows[1][0]['node_terms'][0]['scalar_shell']):
        raise ArithmeticError('Scalar histogram weight changed unexpectedly')
    A,F=rows[0][1:]
    G,H=rows[1][1:]
    relative=lambda x,y: (x-y)/np.maximum(np.maximum(abs(x),abs(y)),1e-65)
    s,q=relative(G,A),relative(H,F)
    max_change=max(float(np.max(abs(s))),float(np.max(abs(q))))
    bound=next(x['upper_relative_alias_bound'] for x in angle_budget(root)['rows']
               if x['azimuth_order']==panel.AZIMUTH)
    return dict(panel=panel.PANEL,q=info['limits'],axis_budget=bound,
                azimuth_34_minus_18_same_q4_moments=relative(A,B).tolist(),
                azimuth_34_minus_18_same_q4_charged=relative(F,C).tolist(),
                q6_minus_q4_same_azimuth_34_moments=s.tolist(),q6_minus_q4_same_azimuth_34_charged=q.tolist(),
                max_observed_q_only_drift=max_change,passes_3e_minus_5_q_only=max_change<=LIMIT,
                raw_point_receipt_sha256=[hashlib.sha256(p.read_bytes()).hexdigest() for p in paths],
                scope='One pre-crossing native transfer panel and two observed scalar-q orders, not a closed bridge or continuum-q error bound.')


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('root',type=Path)
    p.add_argument('receipts',type=Path,nargs=2)
    a=p.parse_args()
    print(json.dumps(run(a.root,a.receipts),indent=2,allow_nan=False))
