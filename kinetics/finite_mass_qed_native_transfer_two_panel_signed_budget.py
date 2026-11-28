"""Apply the 34-point azimuth-only bound to two demonstrative signed panels."""
import argparse
import hashlib
import json
from math import fsum
from pathlib import Path

import numpy as np

from finite_mass_qed_native_transfer_axis_probe import setup
from finite_mass_qed_native_transfer_azimuth_bound import envelope,run as angle_budget
from finite_mass_qed_native_transfer_azimuth_signed_budget import signed_budget
from finite_mass_qed_native_transfer_high_azimuth_past_receipt import array as p2
from finite_mass_qed_native_transfer_high_azimuth_receipt import array as p227


def build_ledgers(meta,row,charged,expected):
    forward=[]
    inverse=[]
    for z in row['node_terms']:
        q=z['q']
        weight=abs(meta['omega']-np.hypot(meta['mass'],q))
        if weight<=0 or int(np.sign(meta['omega']-np.hypot(meta['mass'],q)))!=expected:
            raise ArithmeticError('Expected a fixed kinematic sign on the complete panel')
        f,b=z['q_node_coefficients'][0][:2]
        forward.append(float(weight*f))
        inverse.append(float(weight*b))
    A,B=fsum(forward),fsum(inverse)
    if max(abs((A*expected-charged[0])/A),abs((B*expected-charged[1])/B),
           abs(((A-B)*expected-charged[2])/max(A,B)))>5e-13:
        raise ArithmeticError('Independent nonnegative charge weights did not close')
    return A,B


def run(root,paths,order):
    if len(paths)!=2 or order not in (4,6):
        raise ArithmeticError('Require the same complete q order on both selected panels')
    angle_budget(root)
    eps=envelope(34)
    positive=[]
    for array,panel,path in zip((p2,p227),(2,227),paths,strict=True):
        info,_,_=setup(root,panel)
        row,_,c=array(root,path,order,info)
        s=-info['transfer_sign'] # transfer in the charged sector is omega minus scalar energy
        A,B=build_ledgers(info,row,c,s)
        R=signed_budget([A,B],[s,-s],eps)
        positive.append([A,B,s,R])
    (A,B,s,u),(C,D,t,v)=positive
    return dict(q_order=order,azimuth_order=34,scope='Only two separate fully evaluated panels at opposite kinematic signs. Exact azimuth discretization only (frozen q/cos/radial rule); no signed guarantee for the full bridge.',panel_order=[2,227],
        source_sha256=[hashlib.sha256(p.read_bytes()).hexdigest() for p in paths],
        per_panel_net=[u,v],
        two_panel_forward=signed_budget([A,C],[s,t],eps),
        two_panel_inverse=signed_budget([B,D],[s,t],eps),
        two_panel_net=signed_budget([A,B,C,D],[s,-s,t,-t],eps))


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('root',type=Path)
    p.add_argument('q_order',type=int,choices=(4,6))
    p.add_argument('paths',type=Path,nargs=2)
    a=p.parse_args()
    print(json.dumps(run(a.root,a.paths,a.q_order),indent=2,allow_nan=False))
