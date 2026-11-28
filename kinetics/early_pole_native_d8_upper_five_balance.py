"""Preserve an exact geometric and four paired numerical occupation moments."""
import argparse
from fractions import Fraction as F
import json
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np
from scipy.linalg import qr
from scipy.optimize import linprog

from early_pole_native_cold_bose_reweight import address
from early_pole_native_d8_planned_upper_real import DATE,context,digest,reduce
from early_pole_native_d8_upper_checkpoint_pack import unpack
from early_pole_native_d8_upper_balanced_smooth_switch import moment,shape
from early_pole_native_d8_upper_switch_profile import KNOTS,TUBE,analyze,profile

PREV='87b4f4726957f570b8cc05690a4c1bd071dcb0768f563066c2bdd450c8c1aed8'
SIGNED='72cabde0e31582f42f82e5ba1bf91b3661c389df11ae1f6a7ecd85c08c3f8e5f'


def exact_solve(A,b):
    n=len(b)
    if len(A)!=n or any(len(t)!=n for t in A):
        raise ValueError('Expected a square exact balance system')
    G=[list(row)+[rhs] for row,rhs in zip(A,b,strict=True)]
    for j in range(n):
        i=max(range(j,n),key=lambda k:abs(G[k][j]))
        if not G[i][j]:
            raise ArithmeticError('Singular chosen exact geometric balance system')
        G[i],G[j]=G[j],G[i]
        r=G[j][j]
        G[j]=[t/r for t in G[j]]
        for i in range(n):
            if i!=j:
                r=G[i][j]
                G[i]=[x-r*y for x,y in zip(G[i],G[j],strict=True)]
    return [row[-1] for row in G]


def ledger(root):
    source_bytes=(root/f'early-pole-native-d8-planned-upper-real-{DATE}.json').read_bytes()
    z=json.loads(source_bytes)
    with TemporaryDirectory() as d:
        p=Path(d)
        for m in (1,2):
            unpack(root/f'd8-upper-native-real-mesh{m}-{DATE}.jsonl.gz',p/f'mesh{m}',m)
        if reduce(root,p)!=z:
            raise ArithmeticError('Original numerical gate must exactly replay')
        allrows=[]
        for m in (1,2):
            C,E,bins,f,_=context(root,m)
            mass=F(C['scalar_mass'])
            r=[]
            for file in sorted((p/f'mesh{m}').glob('upper-*.json')):
                data=file.read_bytes()
                if digest(data)!=z['validated_node_file_sha256'][m-1][file.name]:
                    raise ArithmeticError('Exact admitted whole-aperture records required')
                t=json.loads(data)['record']
                c=t['contract']
                q=F(c['q'])
                w=F(c['weight'])*q*q
                energy=F(float(np.hypot(c['q'],float(mass))))
                ea=F(float(c['q']*c['q']/(float(energy)+float(mass))))
                a,b,s=map(F,t['angle'])
                f0=F(f[address(bins,[c['bounds']])[0]])
                r.append((q,w,w*ea,f0*b/(a+f0*s),w*(a+f0*s)/energy))
            allrows.append(sorted(r))
    return allrows,[tuple(map(F,E[j:j+2])) for j in z['panel_ids']],digest(source_bytes)


def basis(panels):
    C=[]
    templates=[(5,20,75),(7,71,97),(10,45,55),(48,64,98),
               (24,34,78),(2,65,96),(3,16,41)]
    for i,(a,b) in enumerate(panels):
        # Vary the predeclared in-panel knot locations. A single
        # repeated template can make both mesh weight rows degenerate.
        d=b-a
        t=templates[i % len(templates)]
        k=[(a+d*F(v,100),F(u)) for v,u in zip(t,(0,1,0),strict=True)]
        if k[-1][0]<KNOTS[0][0] or KNOTS[-1][0]<k[0][0]:
            C.append(k)
    return C


def sample_moments(r,eval_shape):
    return [sum(x[j]*eval_shape(x[0]) for x in r) for j in (1,2)]


def run(root,signed,balanced):
    a,b=signed.read_bytes(),balanced.read_bytes()
    if [digest(a),digest(b)]!=[SIGNED,PREV]:
        raise ArithmeticError('Require exact signed and single-balance inputs')
    z=json.loads(a); n=F(z['held_n'])
    rows,panels,h=ledger(root)
    if z['upper_sha256']!=h:
        raise ArithmeticError('Original two archived meshes must match the signed input')
    B=basis(panels)
    d=[TUBE*moment(KNOTS),*sample_moments(rows[0],profile),*sample_moments(rows[1],profile)]
    C=[[moment(p),*sample_moments(rows[0],lambda q:shape(q,p)),
                  *sample_moments(rows[1],lambda q:shape(q,p))] for p in B]
    M=np.asarray(C,dtype=float).T
    scales=np.max(np.abs(M),axis=1)
    if np.min(scales)<=0:
        raise ArithmeticError('Need five nontrivial condition rows')
    U,s,Vt=np.linalg.svd(M/scales[:,None],full_matrices=False)
    if min(s)<=1e-12:
        raise ArithmeticError('Candidate dimensionless quadrature constraints are numerically dependent')
    rhs=U.T @ (-np.asarray(d,dtype=float)/scales)/s
    n0=len(B)
    eye=np.eye(n0)
    A=np.c_[np.r_[eye,-eye],-np.ones(2*n0)]
    target=linprog(np.r_[np.zeros(n0),1.],A_ub=A,b_ub=np.zeros(2*n0),
                   A_eq=np.c_[Vt,np.zeros(5)],b_eq=rhs,bounds=[(None,None)]*n0+[(0,None)],
                   method='highs')
    if not target.success:
        raise ArithmeticError('Could not locate a finite candidate balanced profile')
    coef=list(map(F,target.x[:-1]))
    _,_,I=qr(Vt,pivoting=True,mode='economic')
    I=list(map(int,I[:5]))
    Q=[[C[j][i] for j in I] for i in range(5)]
    original_rows=list(zip(*C,strict=True))
    r=[-v-sum(g*h for g,h in zip(row,coef,strict=True)) for v,row in zip(d,original_rows,strict=True)]
    for i,x in zip(I,exact_solve(Q,r),strict=True):
        coef[i]+=x
    if max(map(abs,coef))>=TUBE or any(v+sum(g*h for g,h in zip(row,coef,strict=True))
                                      for v,row in zip(d,original_rows,strict=True)):
        raise ArithmeticError(('Exact common solution must stay in original tube and conserve every value',
                               float(max(map(abs,coef))),float(target.x[-1])))
    selected=B
    def joint(q):
        return profile(q)+sum(c*shape(q,v) for c,v in zip(coef,selected,strict=True))
    cert=[]
    for m,r in enumerate(rows,1):
        y=analyze([(q,T,W) for q,_,_,T,W in r],n,joint)
        ref=z['meshes'][m-1]
        if abs(y['old_net']/ref['observed_number_sum']-1)>4e-13:
            raise ArithmeticError('Both whole original signed sums must reclose independently')
        if sample_moments(r,joint)!=[0,0] or len(y['common_smooth_witness']['changes'])!=3:
            raise ArithmeticError('Both paired finite occupation number and energy must close exactly')
        cert.append(dict(mesh=m,exact_number_and_centered_occupation_corrections=['0','0'],
                         unperturbed_net=y['old_net'],witness_net=y['smooth_witness_net'],
                         sampled_switch_indices=y['common_smooth_witness']['changes']))
    return dict(scope='One common C1 fixed-kernel perturbation preserving the exact geometric q^2 dq occupation and both complete finite meshes’ q^2 number and q^2 centered-energy quadrature exactly. No physical evolution, no continuum energy or sign claim.',
                relative_amplitude_cap=str(TUBE),greatest_added_bump_amplitude_display=float(max(map(abs,coef))),
                initial_exact_five_defects=list(map(str,d)),exact_five_balances=['0']*5,
                exact_corrections=[dict(coefficient_rational_hex=[hex(c.numerator),hex(c.denominator)],
                                        coefficient_display=float(c),knots=[[str(x),str(y)] for x,y in v])
                                   for c,v in zip(coef,selected,strict=True)],
                corrected_meshes=cert,signed_input_sha256=SIGNED,prior_balance_sha256=PREV)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    for k in ('root','signed','balanced'):
        p.add_argument(k,type=Path)
    print(json.dumps(run(**vars(p.parse_args())),indent=2,allow_nan=False))
