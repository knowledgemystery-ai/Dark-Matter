"""Complete old-chart signed and normalized gross observables on the exact last gap."""
import argparse
from fractions import Fraction as F
import json
from math import fsum,inf,nextafter
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np

from early_pole_native_cold_bose_reweight import address,strip
from early_pole_native_cold_cross_factors import CellChart, DATE, SPECS, load, read
from early_pole_native_cold_mean_from_centered_energy import conditional_q
from early_pole_native_d8_last_upper_gap_canary import PLAN_SHA
from early_pole_native_d8_last_upper_gap_older_plan import SPAN,run as geometry,older
from early_pole_native_d8_planned_upper_real import digest,wire


def widen(a,b):
    return [nextafter(float(a),-inf),nextafter(float(b),inf)]


def replay(root,k,rows):
    q=np.asarray([a['bounds'] for a in rows])
    c,_=read(root/f'early-pole-cell-endpoint-fine-d{k}-x05-state-{DATE}.json.gz')
    s=CellChart(load('fine')[0],SPECS['fine'],k,c['reference_x'])
    n=np.asarray(c['endpoint_occupation'])[address(s.ds.ed,q)]
    W=np.asarray([a['coeff'] for a in rows])
    raw=np.stack([strip(W[:,j],n) for j in range(3)],axis=1)
    m=rows[0]['scalar_mass']
    R=[]; means=[]
    for z in (W,raw):
        if (not np.isfinite(z).all() or np.min(z)<=0 or
                np.max(abs((m*z[:,0]+z[:,2])/z[:,1]-1.))>3e-13
                or np.max(abs((z[:,:,2]+z[:,:,1])/z[:,:,0]-1.))>6e-13):
            raise ArithmeticError('Every positive centered-energy/affine panel component must close')
        R.append(np.array([[fsum(z[:,i,j]) for j in range(3)] for i in range(3)]))
        means.append([widen(*(fsum(d*z[:,0,j]/R[-1][0,j]) for d in conditional_q(
                        q,z[:,0,j],z[:,2,j],m).T)) for j in (0,1)])
    return dict(rows_sha256=digest(wire(rows)),weighted_totals=R[0].tolist(),raw_totals=R[1].tolist(),
                conditional_gross_mean_q=means,coefficients_by_weighting=[W,raw])


def panel_hold(A,B,held):
    if A.shape!=B.shape or A.ndim!=3 or A.shape[1:]!=(3,3) or np.min([A,B])<=0 or not np.isfinite([A,B]).all():
        raise ArithmeticError('Expected both exact positive charts for each retained panel')
    L,H=np.minimum(A,B),np.maximum(A,B)
    if max(float(np.max(abs(A/B-1.))),float(np.max(abs(A.sum(axis=0)/B.sum(axis=0)-1.))))>6e-5:
        raise ArithmeticError('Original aperture panel and total discrepancy gate remains unchanged')
    out=[]
    for i in range(3):
        lo=sum(held*F(a)-F(b) for a,b in zip(L[:,i,2],H[:,i,1],strict=True))
        hi=sum(held*F(a)-F(b) for a,b in zip(H[:,i,2],L[:,i,1],strict=True))
        nai=sum(map(F,L[:,i,1])); nax=sum(map(F,H[:,i,1]))
        dmin=sum(map(F,L[:,i,2])); dmax=sum(map(F,H[:,i,2]))
        out.append(dict(exact_held_net_bounds=[str(lo),str(hi)],observed_held_net=widen(lo,hi),
                        sign=int(lo>0)-int(hi<0),observed_neutral_occupation=widen(nai/dmax,nax/dmin)))
    return out


def run(root):
    p=(root/f'early-pole-native-d8-last-upper-gap-plan-{DATE}.json').read_bytes()
    P=json.loads(p)
    if digest(p)!=PLAN_SHA or geometry(root)!=P:
        raise ArithmeticError('Exact published geometry and complete old row paths must replay first')
    r=(root/f'early-pole-native-d8-upper-exact-d2d4-reference-{DATE}.json').read_bytes()
    legacy=json.loads(r)
    data=[]; budgets=[]
    for k,ref in zip((2,4),P['older_complete_archive_paths'],strict=True):
        tmp=[]; cert=[]
        with TemporaryDirectory() as d:
            for m,w in enumerate(ref,start=1):
                rows=[]
                a=older(root,k,m,Path(d),legacy,selected_rows_sink=rows.extend)
                if a!=w or [b['bounds'] for b in rows]!=a['intervals']:
                    raise ArithmeticError('Do not substitute or rerun any frozen old-chart panel')
                z=replay(root,k,rows)
                tmp.append(z.pop('coefficients_by_weighting'))
                cert.append(z)
        n=F(ref[0]['held_occupation'])
        W=[[a[i] for a in tmp] for i in (0,1)]
        bounds=panel_hold(*W[0],n)
        _=panel_hold(*W[1],n)
        data.append(dict(level=k,exact_panels=len(ref[0]['intervals']),held_occupation=float(n),
                         by_mesh=cert,weighted_held_per_moment=bounds,
                         paired_max_component_difference_by_weighting=[float(np.max(abs(A/B-1.))) for A,B in W]))
        budgets.append([[np.asarray(m[name]) for m in cert] for name in ('weighted_totals','raw_totals')])
    rates=[]
    for i,f in enumerate(('weighted','scalar_factors_removed')):
        A,B=[np.asarray(z[i]) for z in budgets]
        rates.append(dict(weighting=f,D4_over_D2_low_high=[(B.min(axis=0)/A.max(axis=0)).tolist(),(B.max(axis=0)/A.min(axis=0)).tolist()],
                          D4_minus_D2_gross_mean_q_by_mesh=[
                           [widen(*[c-g for c,g in zip(data[1]['by_mesh'][m]['conditional_gross_mean_q'][i][j],
                                      data[0]['by_mesh'][m]['conditional_gross_mean_q'][i][j][::-1],strict=True)]) for j in (0,1)]
                           for m in (0,1)]))
    return dict(aperture=SPAN,geometry_sha256=PLAN_SHA,earlier_upper_receipt_sha256=digest(r),
                moment_order=['number','scalar_energy','centered_scalar_energy'],process_order=['forward','inverse'],
                charts=data,contrasts=rates,scope='Previously archived complete D2/D4 panels only. No D8 result, total over the untouched cold range, numerical continuum guarantee or physical model inference.')


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('root',type=Path)
    print(json.dumps(run(p.parse_args().root),indent=2,allow_nan=False))
