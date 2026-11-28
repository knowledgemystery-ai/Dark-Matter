"""Invert the exact finite cap envelope at one prescribed held margin."""
import argparse
from fractions import Fraction as F
from hashlib import sha256
import json
from math import inf,nextafter
from pathlib import Path

from fd_portal_entropy_held_cap_envelope import convert
from fd_portal_entropy_joint_matrix_margin import DATE,MATRIX_SHA

ENVELOPE_SHA='8a2ce3fcd87b816740f7b99ccca9350d330e86f5feb13e573fb91c867bdf2801'
TARGET=F('1e-6')


def invert(envelope,H,R,width,margin):
    L=[tuple(map(F,c)) for c in envelope['affine_exact_upper_lines']]
    K=[(F(t['cap']),F(t['lower']),list(map(F,t['anchor']))) for t in envelope['exact_knots']]
    if any(s<0 or (s==0 and margin>b) for s,b in L):
        raise ArithmeticError('These accepted duals do not bracket the prescribed target')
    start,end=K[0][0],K[-1][0]
    if not min(s*start+b for s,b in L)<margin<K[-1][1]:
        raise ValueError('Target not strictly bracketed by both archived cap endpoints')
    needed=max((margin-b)/s for s,b in L if s>0)
    for a,b in zip(K[:-1],K[1:],strict=True):
        if a[1]<margin<=b[1]:
            p=(margin-a[1])/(b[1]-a[1])
            d=[x*(1-p)+y*p for x,y in zip(a[2],b[2],strict=True)]
            suff=a[0]*(1-p)+b[0]*p
            break
    else:
        raise ArithmeticError('No positive exact bracket from the convex interpolated controls')
    w=[F(float(x)) for x in width]
    area=sum(a*b for a,b in zip(w,d,strict=True))
    realized=max(2*sum(w)*abs(a-b)/(u+v) for a,b,u,v in zip(d[:-1],d[1:],w[:-1],w[1:],strict=True))
    if not 0<=min(d)<=max(d)<=1 or not start<needed<=realized<=suff<=end or area>F(envelope['exact_clock_ceiling']):
        raise ArithmeticError('Failed the exact convex interpolation area and slew guards')
    determinants=[]
    for A,B in zip(H,R,strict=True):
        Q=lambda i,j: F(float(A[i][j]))+sum((1-x)*F(float(z[i][j])) for x,z in zip(d,B,strict=True))+(margin if i==j else 0)
        a,b,c,e=Q(0,0),Q(0,1),Q(1,0),Q(1,1)
        det=a*e-((b+c)/2)**2
        if max(a,e)>=0 or det<=0:
            raise ArithmeticError('Both exact interpolated held matrices must be strictly negative')
        determinants.append(det)
    return dict(required_margin=margin,bound_exact=[needed,realized],bound_display=[nextafter(float(needed),-inf),nextafter(float(realized),inf)],
                interpolation_cap_used=suff,strict_shared_control=d,strict_negative_determinants=determinants,
                exact_witness_area=area,certified_gap=float(realized-needed))


def run(root,margin):
    a=(root/f'fd-portal-entropy-held-cap-envelope-{DATE}.json').read_bytes()
    b=(root/f'fd-portal-entropy-minimum-slew-matrices-{DATE}.json').read_bytes()
    if [sha256(t).hexdigest() for t in (a,b)]!=[ENVELOPE_SHA,MATRIX_SHA]:
        raise ArithmeticError('The two published exact input archives are mandatory')
    K=json.loads(a)
    X=json.loads(b)['rows']
    W=X[0]['exact_binary_widths']
    if not all(x['exact_binary_widths']==W for x in X):
        raise ArithmeticError('A single held clock is required')
    c=invert(K,[z['normalized_reference_form'] for z in X],[z['normalized_interval_excess_forms'] for z in X],W,margin)
    return convert(dict(**c,scope='Inverse of a finite parameter-bound only. Fixed observed numerical matrix pair, fixed clock budget, no arbitrary waveform or continuum/physical result.',
                        archive_sha256=ENVELOPE_SHA,matrix_sha256=MATRIX_SHA))


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('root',type=Path)
    p.add_argument('--margin',type=F,default=TARGET)
    a=p.parse_args()
    print(json.dumps(run(**vars(a)),indent=2,allow_nan=False))
