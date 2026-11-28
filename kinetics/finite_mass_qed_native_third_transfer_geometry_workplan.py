"""Preplan balanced third-chart shards with geometry counts, not rates."""
import argparse
import json
from math import hypot
from pathlib import Path

import numpy as np
from scipy.special import roots_legendre

from finite_mass_qed_native_scalar_bridge_receipt import read
from finite_mass_qed_native_third_transfer_azimuth_canary import data
from finite_mass_qed_timelike_pole_angular_reference import angular_knots
from finite_mass_qed_timelike_pole_batched_absorption_reference import spacelike_parent_minimum


def weight(ch,k,w,es,q,order):
    P,F=ch
    a,_=angular_knots(ch,k,w,es,q,allow_sum_boundaries=True)
    gauss=roots_legendre(order)[0]
    x=((a[1:]+a[:-1])[:,None]/2+(a[1:]-a[:-1])[:,None]*gauss/2).ravel()
    t=es-w
    hi=max(P.E[-1],F.E[-1]+t)
    count=0
    for u in x:
        v=hypot(q*np.sqrt((1-u)*(1+u)),q*u-k)
        s=(t-v)*(t+v)
        if s>=0:
            continue
        A=P.m**2+s-F.m**2
        lo=(spacelike_parent_minimum(P.m,F.m,t,v,s) if t>=0 else
            (-A*t+v*np.sqrt(A*A-4*P.m**2*s))/(-2*s))
        if lo>=hi:
            continue
        z=np.unique(np.clip(np.r_[lo,hi,P.E,F.E+t],lo,hi))
        r=(z[1:]+z[:-1])/2
        f=np.r_[0.,P.f,0.][np.searchsorted(P.E,r)]
        g=np.r_[0.,F.f,0.][np.searchsorted(F.E,r-t)]
        count+=int(np.count_nonzero((f>0)|(g>0)))*order
    return int(len(x)),count


def balanced(entries,width):
    if not 2<=width<=8 or not entries or any(x[1]<=0 for x in entries) or len({x[0] for x in entries})!=len(entries):
        raise ArithmeticError('Unique positive work proxies and 2–8 shards required')
    ids=[[] for _ in range(width)]
    total=[0]*width
    for i,w in sorted(entries,key=lambda x:(-x[1],x[0])):
        j=min(range(width),key=lambda q:(total[q],q))
        ids[j].append(i);total[j]+=w
    if sorted(x for row in ids for x in row)!=sorted(x[0] for x in entries):
        raise ArithmeticError('Each exact candidate panel must be planned once')
    return [dict(panels=sorted(row),estimated_proxy=w) for row,w in zip(ids,total,strict=True)]


def run(archive,shards):
    meta,ch=data(archive)
    row=read(archive)
    data_rows=[]
    for a in row:
        q=sum(a['limits'])/2
        E=hypot(q,meta['m'])
        x,y=weight(ch,meta['k'],meta['w'],E,q,8)
        data_rows.append(dict(panel=a['panel'],midpoint=q,cosine_slots=x,radial_slots_in_supported_cells=y,
                              scalar_transfer_sign=int(np.sign(E-meta['w'])),work_proxy=x+y))
    jobs=balanced([(a['panel'],a['work_proxy']) for a in data_rows],shards)
    usual=np.array_split(data_rows,shards)
    simple=[sum(pi['work_proxy'] for pi in q) for q in usual]
    return dict(scope='Third geometry-only runtime planning at each frozen midpoint. Not actual runtime or a numerical integral.',
                raw_archive_sha256=meta['archive_sha256'],output_azimuth=34,radial_cosine_geometry_order=8,
                planned_worker_count=shards,static_similar_panel_count_proxy=simple,
                matched_geometry_shards=jobs,panel_work_proxies=data_rows)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('archive',type=Path);p.add_argument('shards',type=int)
    a=p.parse_args();print(json.dumps(run(**vars(a)),indent=2,allow_nan=False))
