"""Endpoint cold derivative on exact archived receiver states, not a tangent extrapolation."""
import argparse
import json
from pathlib import Path

import numpy as np

from one_to_two_q_first_geometry_fixture import build
from one_to_two_q_first_receiving_flow_receipt import rd

GRID='f56068612c53e1f2b30df7ca89a58f78e01c63f25bb49970cf7d35b0220f261a'
D='2026-11-28'
CUTS=(.001,.003,.01,.1)


def chart(k,y,n):
    raw,g,blocked=k.event(y)
    byvol=np.bincount(k.ip,weights=(1-k.wp)*raw,minlength=n)+np.bincount(k.ip+1,weights=k.wp*raw,minlength=n)
    if blocked.any() or abs(np.sum(byvol)-np.sum(raw))>5e-15*np.sum(g):
        raise ArithmeticError('Scalar number slope and common reaction extent must agree')
    N=y[:n]*k.phi_volume;original=k.rhs(0.,y)[:n]*k.phi_volume
    if max(abs(byvol-original))>5e-15*np.sum(g):
        raise ArithmeticError('Direct receiving decomposition mismatches native derivative')
    lo,hi=k.edges[:-1],k.edges[1:]
    rows=[]
    for cut in CUTS:
        z=np.maximum(np.minimum(hi,cut)**3-lo**3,0)/(hi**3-lo**3)
        A=float(np.dot(z,N));d=float(np.dot(z,byvol))
        whole=hi<=cut
        crossing=(lo<cut)&(hi>cut)
        full=float(np.sum(byvol[whole]))
        w=byvol[crossing]
        # Support-only bounds for assigning each signed shell mass slope,
        # not bounds on unknown sub-shell transport.
        dmin=full+float(np.minimum(w,0.).sum());dmax=full+float(np.maximum(w,0.).sum())
        if min(A,d)<0 or not dmin-1e-13<=d<=dmax+1e-13:
            raise ArithmeticError('Published cold endpoint should retain positive slope')
        rows.append(dict(q_cut=cut,fractional_scalar_mass=A,fractional_instantaneous_dN_dtGamma=d,
               instantaneous_log_derivative=d/A,instantaneous_N_over_dN=A/d,
               direct_event_number_slope=float(np.sum(raw[k.qphi<cut])),
               signed_boundary_allocation_slope_lower=dmin,signed_boundary_allocation_slope_upper=dmax))
    return dict(generated_N=float(np.sum(N)),total_projected_dN=float(np.sum(byvol)),cuts=rows)


def run(results):
    r,_=rd(results/f'one-to-two-q-first-receiving-flow-{D}.json',GRID)
    rows=[]
    for c in r['charts']:
        n=c['receiving_shells']; k=build(2) if n==180 else build(2,receiving_n=n)
        f=f'q-and-angle-late-traces-{D}/qE2-16000' if n==180 else f'q-first-receiving-flow-{D}/s{n}-n16000'
        v,h=rd(results/(f+'.json.gz'),c['clocks'][-1]['raw_sha256'])
        d=v['flow'];y=np.asarray(d['terminal_state'])
        if (d['tGamma'],d['seed'],d['n_steps'])!=(.02,.99,16000) or y.shape!=(2*n,):
            raise ArithmeticError('Archived endpoint identity')
        rows.append(dict(receiving_shells=n,raw_sha256=h,**chart(k,y,n)))
    return dict(scope='Instantaneous uncapped diagnostic slope at tΓ=.02, not evidence of future evolution, saturation time, continuum or a physical model.',
                exact_grid_reference=GRID,cases=rows)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('results',type=Path)
    print(json.dumps(run(**vars(p.parse_args())),indent=2,allow_nan=False))
