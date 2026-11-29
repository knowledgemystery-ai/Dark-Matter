"""One measured number/heat pair cannot identify three fixed-kernel flavor weights."""
import argparse
import gzip
from itertools import combinations
from hashlib import sha256
import json
from pathlib import Path

import numpy as np

from fd_portal_lepton_nullcline_cross import at_force,PositivePortal
from boost_axis_elastic_heat_reference import integrate,leptons

PIN='b01ec16d8e9f7d9d6b126ebee0d104f8679ca0ed96fe8cbdfc6a201ed60fe52a'


def run(source):
    b=source.read_bytes()
    if sha256(b).hexdigest()!=PIN:raise ArithmeticError('Exact finite-force measurement states')
    a={(r['T_SM'],r['ratio']):r['solved'] for r in json.loads(gzip.decompress(b))['rows'] if r['ratio']!=1.}
    p=PositivePortal((13,36,26),tail=65.)
    finer=PositivePortal((17,44,32),tail=70.)
    out=[];grids=[];pool=[]
    for T,R in ((.05,.8),(.05,1.2),(.3,.8),(.3,1.2),(.6882487043,.8),(.6882487043,1.2)):
        Td=T*R;b=(Td-T)/(T*Td)
        def current(eta,refined=False):
            t,_=at_force(T,Td,eta,finer if refined else p)
            q=np.array([-integrate(T,Td,eta,m,n=28 if refined else 22,cut=40. if refined else 35.) for m in leptons])
            return np.stack((t[:,0],t[:,1]+q)),t[:,2]+b*q
        rows=[];small=[];refinement=[]
        for which in ('number_eta','combined_heat_eta'):
            eta=a[T,R][which];C,S=current(eta)
            if min(S)<=0:raise ArithmeticError('Every channel dissipates')
            norm=np.sum(abs(C),axis=1);mat=C/norm[:,None]
            vv=np.cross(mat[0],mat[1])
            if max(abs(vv))<1e-9:raise ArithmeticError('Need rank two to interpret one blind direction')
            vv/=max(abs(vv))
            if vv[2]<0:vv=-vv
            w=np.stack((1-.8*vv,1+.8*vv))
            cols=(C@w.T).T;target=C.sum(axis=1)
            residual=float(np.max(abs(cols-target)/norm))
            if w.min()<.19 or residual>1e-12 or max(abs((w@S)/sum(S)-1))>1e-12:
                raise ArithmeticError('Exact two-current and entropy degeneracy at the pinned state')
            deriv=[]
            for dh in (1e-4,5e-5):
                H=(current(eta+dh)[0]-current(eta-dh)[0])/(2*dh)
                deriv.append((H@w.T).T/H.sum(axis=1))
            if np.max(abs(deriv[1]-deriv[0]))>2e-6:
                raise ArithmeticError('Local slope response must survive centered refinement')
            probe,_=current(eta+.02)
            gap=(probe@(w[1]-w[0]))/np.sum(abs(probe),axis=1)
            sing=np.linalg.svd(mat,compute_uv=False)
            fresh,_=current(eta,True)
            new=fresh/norm[:,None]
            small.append(mat);refinement.append(new)
            pool.append((dict(T=T,ratio=R,kind=which),mat,new))
            rows.append(dict(kind=which,eta=eta,unit_blind_direction=vv.tolist(),
                weight_vectors=w.tolist(),two_row_singular_values=sing.tolist(),
                exact_snapshot_max_relative_difference=residual,
                normalized_weighted_slopes=deriv[-1].tolist(),
                neighboring_eta_002_current_difference_in_unsigned_units=gap.tolist()))
        seq=np.concatenate(small)
        s=np.linalg.svd(seq,compute_uv=False)
        e=float(np.linalg.norm(np.concatenate(refinement)-seq,2))
        out.append(dict(T=T,ratio=R,rows=rows,stacked_condition=s[0]/s[-1],stacked_singular=s.tolist(),
                       finer_vs_base_operator_norm=e,resolved_relative_to_rule_change=bool(s[-1]>e)))
        grids.append(seq)
    s=np.linalg.svd(np.concatenate(grids),compute_uv=False)
    cand=[]
    for (a,A,AA),(b,B,BB) in combinations(pool,2):
        M=np.concatenate((A,B))
        sv=np.linalg.svd(M,compute_uv=False)
        e=float(np.linalg.norm(np.concatenate((AA,BB))-M,2))
        cand.append(dict(states=[a,b],minimum_singular=float(sv[-1]),condition=float(sv[0]/sv[-1]),
                         observed_refinement_operator_norm=e))
    winner=min(cand,key=lambda row:row['condition'])
    return dict(best_two_states_under_this_row_normalization=winner,all_two_state_designs=len(cand),scope='Fixed-kernel flavor-weight identifiability of exact laboratory currents; specified rows only, no physical couplings or model fit.',
                exact_archive_sha256=PIN,states=out,all_states_singular_values=s.tolist(),all_states_condition=s[0]/s[-1])


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('source',type=Path)
    print(json.dumps(run(**vars(p.parse_args())),indent=2,allow_nan=False))
