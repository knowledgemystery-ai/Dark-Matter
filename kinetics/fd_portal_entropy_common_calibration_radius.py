"""Threshold for uniformly attenuating a fixed feasible held suppression vector."""
import argparse
from fractions import Fraction as F
from hashlib import sha256
import json
from math import inf,nextafter
from pathlib import Path

from fd_portal_entropy_held_cap_envelope import convert
from fd_portal_entropy_joint_matrix_margin import DATE,MATRIX_SHA,exact_forms

ENVELOPE='8a2ce3fcd87b816740f7b99ccca9350d330e86f5feb13e573fb91c867bdf2801'
CAPS=(F(14),F(16))
TARGETS=(F(0),F('1e-6'))


def sym(A):
    return A[0][0],(A[0][1]+A[1][0])/2,A[1][1]


def det(K):
    a,b,d=K
    return a*d-b*b


def negative(A):
    return max(A[0],A[2])<0 and det(A)>0


def radius(M,P,r):
    if min(P[0],P[2])<0 or det(P)<0:
        raise ArithmeticError('Prove the common scale moves by a positive-semidefinite direction')
    def at(t):
        return (M[0]+t*P[0]+r,M[1]+t*P[1],M[2]+t*P[2]+r)
    if not negative(at(F(0))) or negative(at(F(1))):
        raise ArithmeticError('Expected strict nominal success and failure at total suppression loss')
    a,b=F(0),F(1)
    for _ in range(72):
        s=(a+b)/2
        if negative(at(s)):
            a=s
        else:
            b=s
    if not negative(at(a)) or negative(at(b)):
        raise ArithmeticError('Exact cutoff is not strictly bracketed')
    return dict(interval=[a,b],pass_endpoint=at(a),fail_endpoint=at(b),monotone_direction=P)


def run(root):
    a=(root/f'fd-portal-entropy-held-cap-envelope-{DATE}.json').read_bytes()
    b=(root/f'fd-portal-entropy-minimum-slew-matrices-{DATE}.json').read_bytes()
    if [sha256(x).hexdigest() for x in (a,b)]!=[ENVELOPE,MATRIX_SHA]:
        raise ArithmeticError('Use the exactly admitted held shapes and clock')
    X=json.loads(b)['rows']; A=json.loads(a)
    E,R=exact_forms([t['normalized_reference_form'] for t in X],[t['normalized_interval_excess_forms'] for t in X])
    w=[F(float(t)) for t in X[0]['exact_binary_widths']]
    area=F(A['exact_clock_ceiling'])
    out=[]
    for cap in CAPS:
        (x,)=[z for z in A['exact_knots'] if F(z['cap'])==cap]
        d=list(map(F,x['anchor']))
        if min(d)<0 or max(d)>1 or sum(t*v for t,v in zip(w,d,strict=True))>area or any(
              2*sum(w)*abs(k-l)>cap*(u+v) for k,l,u,v in zip(d[:-1],d[1:],w[:-1],w[1:],strict=True)):
            raise ArithmeticError('Nominal witness must satisfy the original exact box, cost and variation')
        P=[[[sum(k*v[i][j] for k,v in zip(d,t,strict=True)) for j in range(2)] for i in range(2)] for t in R]
        M=[sym([[e[i][j]-p[i][j] for j in range(2)] for i in range(2)]) for e,p in zip(E,P,strict=True)]
        bud=[]
        for rho in TARGETS:
            a=[radius(m,sym(p),rho) for m,p in zip(M,P,strict=True)]
            lo=min(z['interval'][0] for z in a)
            hi=min(z['interval'][1] for z in a)
            bud.append(dict(required_margin=rho,shared_cutoff=[lo,hi],display=[nextafter(float(lo),-inf),nextafter(float(hi),inf)],
                            two_view_certificates=a,strict_limit_view=[i for i,z in enumerate(a) if z['interval'][1]==hi]))
        out.append(dict(cap=cap,unchanged_held_clock_ceiling=area,frozen_profile=d,calibration_results=bud))
    return convert(dict(scope='Common multiplicative under-delivery of frozen held controls; no retuning, waveform, physical control condition, or continuum model. Every attenuation reduces the exact cost and adjacent variation.',
                        fixed_envelope_sha256=ENVELOPE,matrix_sha256=MATRIX_SHA,rows=out))


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('root',type=Path)
    print(json.dumps(run(p.parse_args().root),indent=2,allow_nan=False))
