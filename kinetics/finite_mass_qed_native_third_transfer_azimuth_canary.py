"""Test third-chart transfer geometry and three-node arithmetic independently."""
import argparse
from fractions import Fraction as F
from hashlib import sha256
import json
from math import hypot,sqrt
from pathlib import Path

import numpy as np

from finite_mass_qed_native_scalar_bridge_receipt import read
from finite_mass_qed_native_transfer_azimuth_bound import RBAR
from finite_mass_qed_native_transfer_quadratic_azimuth_bound import tightened
from finite_mass_qed_native_transfer_three_azimuth_canary import three_node
from finite_mass_qed_timelike_pole_angular_reference import angle
from finite_mass_qed_timelike_pole_batched_absorption_reference import load,pole

RAW_SHA='be5992171dd5d7c106ba409b9b12eece877db8d57985eb3bfc7ac3a97681ac70'
TARGETS={3:[0.0015945873723484936,0.0016888252407525365],
         329:[0.0034989949858613423,0.0036223460291770625]}


def data(path):
    d,ch,_=load('third')
    k=.0015
    w,R=pole(ch,'T',k)
    m=d['checkpoints'][-1]['scalar_pole_over_T']
    klo,khi=F('0.001499999'),F('0.001500001')
    wlo,whi=F('0.00230521'),F('0.00230524')
    mi=F('0.002999999')
    c=(whi**2-klo**2)/2
    v=wlo**2-(c/mi)**2
    if not (klo<=F(k)<=khi and wlo<=F(w)<=whi and F(ch[1].m)>=mi and
            wlo*mi>c and v>0 and khi**2<RBAR**2*v):
        raise ArithmeticError('Third frozen pole does not reproduce the exact propagation bound')
    raw=path.read_bytes()
    if path.suffix=='.gz':
        from gzip import decompress
        raw=decompress(raw)
    if sha256(raw).hexdigest()!=RAW_SHA:
        raise ArithmeticError('Need exact coarse third archive; no fine-state substitution')
    a=read(path)
    if (len(a)!=336 or [z['panel'] for z in a]!=list(range(336)) or
        a[0]['limits'][0]!=.0015 or a[-1]['limits'][1]!=.004 or
        any(z['grid']!='third' or z['band']!='transfer_bridge' or z['omega']!=w or
            z['mesh']!=[2,4,5,12] for z in a) or
        any(x['limits'][1]!=y['limits'][0] for x,y in zip(a[:-1],a[1:],strict=True))):
        raise ArithmeticError('Original exact third coarse support not complete')
    t=[]; c2=[]
    for z in a:
        q=sum(z['limits'])/2
        t.append(hypot(m,q)-w)
        x=z['number_scalar_energy_and_centered_coefficients']
        c2.append(abs((w-m)*x[0][1]-x[2][1]))
    i=max((j for j,x in enumerate(t) if x<0),key=c2.__getitem__)
    j=max((j for j,x in enumerate(t) if x>0),key=c2.__getitem__)
    if (i,j)!=tuple(TARGETS) or any(a[n]['limits']!=TARGETS[n] for n in TARGETS):
        raise ArithmeticError('Original targets must be selected independently by coarse gross magnitude')
    return dict(grid='third',w=w,k=k,m=m,residue=R,geometry_panels=len(a),
                two_sign_panel_counts=[sum(x<0 for x in t),sum(x>0 for x in t)],
                azimuth_denominator_ratio_bound=float(khi)/sqrt(v),
                exact_envelope_N34_upper=float(tightened(34)),archive_sha256=RAW_SHA),ch


def run(archive,j):
    meta,ch=data(archive)
    q=sum(TARGETS[j])/2
    E=hypot(q,meta['m'])
    def v(n,ker):
        return angle(ch,meta['k'],meta['w'],meta['residue'],E,'T',8,(8,n),q,
                     allow_future_spacelike=True,mirror_azimuth=True,transverse_vertex_kernel=ker)
    a,b=v(34,None),v(6,three_node)
    A,B=a[0],b[0]
    g=float(np.max(abs(A[:2]-B[:2])/np.maximum(A[:2],1e-65)))
    c=float(np.max(abs(A-B))/max(max(A[:2]),1e-65))
    if min(A[:2])<=0 or min(B[:2])<=0 or max(c,g)>3e-10 or not np.array_equal(a[1],b[1]) or a[2:]!=b[2:]:
        raise ArithmeticError('Third reflected stock and reduced azimuth failed local gate')
    return dict(meta,panel=j,limits=TARGETS[j],q=q,scalar_transfer_sign=int(np.sign(E-meta['w'])),
                independent_reflected_stock=A.tolist(),three_heavy_node=B.tolist(),
                max_gross_relative_difference=g,max_normalized_difference=c,support_counts=a[1].tolist(),
                cosine_panels=a[2],scope='Third fixed-q azimuth canary only; no paired third q integration, fine-versus-third rate, or physical result.')


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('archive',type=Path)
    p.add_argument('panel',type=int,choices=tuple(TARGETS))
    a=p.parse_args();print(json.dumps(run(a.archive,a.panel),indent=2,allow_nan=False))
