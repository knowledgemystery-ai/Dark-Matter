"""Uniform rational finite-optimization envelope between archived variation caps."""
import argparse
from fractions import Fraction as F
from hashlib import sha256
from itertools import combinations
import json
from pathlib import Path

from fd_portal_entropy_joint_matrix_margin import DATE,EXCESS_AREA,MATRIX_SHA,solve,val
from fd_portal_entropy_joint_margin_cap_curve import CAPS,MIN_SHA

GAP=F('1e-9')
# An exact self-contained bracket applies to this frozen finite affine
# family only. No continuity assumption about physical evolution enters.
MAX_EXTRA=24


def pair_bounds(A,B,L,cap):
    y=(cap-A['cap'])/(B['cap']-A['cap'])
    lo=(1-y)*A['lower']+y*B['lower']
    hi=min(s*cap+i for s,i in L)
    if not 0<=y<=1 or lo>hi:
        raise ArithmeticError('Inconsistent exact cap and held margin bounds')
    return lo,hi


def pieces(K):
    L=[(k['upper_slope'], k['upper']-k['cap']*k['upper_slope']) for k in K]
    cross=set()
    for (a,b),(c,d) in combinations(L,2):
        if a!=c:
            cross.add((d-b)/(a-c))
    D=[]
    for A,B in zip(K[:-1],K[1:],strict=True):
        p,q=A['cap'],B['cap']
        candidates=[p,q,*sorted(x for x in cross if p<x<q)]
        frontier=[(*pair_bounds(A,B,L,c),c) for c in candidates]
        low,high,x=max(frontier,key=lambda t:(t[1]-t[0],-t[2]))
        D.append(dict(interval=[p,q],max_gap=high-low,cap_at_max=x,lower=low,upper=high))
    return L,D


def bracket(archive,cap):
    """Evaluate the archived exact bracket at a rational cap inside the domain."""
    cap=F(cap)
    K=[{key:F(r[key]) for key in ('cap','lower')} for r in archive['exact_knots']]
    L=[tuple(map(F,line)) for line in archive['affine_exact_upper_lines']]
    for A,B in zip(K[:-1],K[1:],strict=True):
        if A['cap']<=cap<=B['cap']:
            return pair_bounds(A,B,L,cap)
    raise ValueError('Cap lies outside the archived exact bracket domain')


def convert(x):
    if isinstance(x,F):
        return str(x)
    if isinstance(x,dict):
        return {k:convert(v) for k,v in x.items()}
    if isinstance(x,(tuple,list)):
        return [convert(t) for t in x]
    return x


def run(root):
    p=(root/f'fd-portal-entropy-minimum-slew-matrices-{DATE}.json').read_bytes()
    q=(root/f'fd-portal-entropy-minimum-slew-budget-{DATE}.json').read_bytes()
    r=(root/f'fd-portal-entropy-joint-margin-cap-curve-{DATE}.json').read_bytes()
    if sha256(p).hexdigest()!=MATRIX_SHA or sha256(q).hexdigest()!=MIN_SHA:
        raise ArithmeticError('Exact archived matrices and independently admitted minimum budget required')
    a=json.loads(p)
    b=json.loads(q)
    prior=json.loads(r)
    opt=a['rows']
    w=opt[0]['exact_binary_widths']
    if any(t['exact_binary_widths']!=w for t in opt):
        raise ArithmeticError('The two numerical views must use the same clock')
    H=[t['normalized_reference_form'] for t in opt]
    R=[t['normalized_interval_excess_forms'] for t in opt]
    budget=min(val(t['unrestricted_area_interval'][1])*EXCESS_AREA for t in opt)
    anchor=b['rows'][1]['strict_feasible_suppression']
    K=[]

    def at(V):
        x=[]
        z=solve(H,R,w,budget,anchor,V,certificate_sink=x.append)
        if len(x)!=1 or x[0]['cap']!=V:
            raise ArithmeticError('Missing exact local certificate')
        K.append(x[0])
        return z

    if [at(V) for V in CAPS]!=prior['shared_cases']:
        raise ArithmeticError('Replay the archived four discrete exact comparisons unchanged')
    fixed=list(CAPS)
    for i in range(MAX_EXTRA+1):
        K.sort(key=lambda x:x['cap'])
        L,D=pieces(K)
        worst=max(D,key=lambda z:z['max_gap'])
        if worst['max_gap']<=GAP:
            break
        if i==MAX_EXTRA:
            raise ArithmeticError('Adaptive uniform envelope did not reach preset rational tolerance')
        x=worst['cap_at_max']
        l,u=worst['interval']
        # Pick a stable decimal split near the maximum, or exact midpoint if
        # the crossing is too close to an already-certified endpoint.
        y=F(format(float(x),".9f"))
        if not (3*l+u)/4<y<(l+3*u)/4:
            y=(l+u)/2
        at(y)
    return convert(dict(scope='Uniform sharp bracket for a fixed finite two-matrix, eight-control optimization only. Not continuous time integration, physical robustness, or a continuum quadrature error.',
                        domain=[fixed[0],fixed[-1]],primary_archive_sha256=MATRIX_SHA,
                        previous_four_cap_receipt_sha256=sha256(r).hexdigest(),exact_clock_ceiling=budget,
                        exact_max_gap=worst['max_gap'],gap_as_decimal=float(worst['max_gap']),
                        goal=GAP,certified_breakpoint_count=len(K),exact_knots=K,affine_exact_upper_lines=L,
                        exact_piecewise_lower_vs_global_upper=D))


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('root',type=Path)
    p.add_argument('--cap',help='Evaluate the admitted archive at an exact decimal or rational cap')
    opt=p.parse_args()
    if opt.cap is not None:
        file=opt.root/f'fd-portal-entropy-held-cap-envelope-{DATE}.json'
        z=bracket(json.loads(file.read_bytes()),F(opt.cap))
        print(json.dumps(dict(cap=opt.cap, exact_margin_interval=convert(z),
                              display_margin=list(map(float,z))),indent=2))
    else:
        print(json.dumps(run(opt.root),indent=2,allow_nan=False))
