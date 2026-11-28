"""Compare number and two scalar-energy signs only after the exact D8 middle gate."""
import argparse
from fractions import Fraction as F
import hashlib
import json
from math import inf,nextafter
from pathlib import Path

from early_pole_native_d8_middle_weighted_run import finish

D4_SHA='efa0301f40a315c9e58fd497dbc325e3a10bd8eaace3a7948a5546affa601e6f'
Q=[5e-6,8e-6]


def above_below(x):
    return nextafter(float(x),-inf),nextafter(float(x),inf)


def net_box(A,B,n):
    """Positive weights are forward and inverse; the signed net isn't."""
    # The held photon occupation n is an additional stimulated forward
    # multiplier. A,B refer to coefficients with scalar weights only.
    low=n*F(A[0])-(1+n)*F(B[1])
    high=n*F(A[1])-(1+n)*F(B[0])
    return (above_below(low)[0],above_below(high)[1]),int(low>0)-int(high<0)


def derive(d4,d8):
    n=F(d8['n'])
    if d4['q']!=Q or d8['q']!=Q or d4['diagnostic_occupation']!=d8['n'] or n<=0:
        raise ArithmeticError('Matched exact apertures and common held probe must agree')
    A=[[v['moments'][m] for v in d4['rows']] for m in range(3)]
    B=[[v[m] for v in d8['weighted_moments_both_D8_meshes']] for m in range(3)]
    if any(min(min(row) for row in k)<=0 for k in A+B):
        raise ArithmeticError('Require positive committed gross coefficients')
    R=d8['weighted_D8_over_D4_low_high']
    out=[]
    for m,(before,after) in enumerate(zip(A,B,strict=True)):
        xs,ys,*_=zip(*before,strict=True)
        M=((min(xs),max(xs)),(min(ys),max(ys)))
        amb=[]
        for i,(lo,hi) in enumerate(M):
            # Recover the original conservative D8 per-component box from
            # its stored ratio bounds. Widen the division and product.
            d=F(nextafter(R[0][m][i],-inf))*F(hi)
            e=F(nextafter(R[1][m][i],inf))*F(lo)
            out_lo,out_hi=above_below(d)[0],above_below(e)[1]
            if any(not out_lo<=v[i]<=out_hi for v in after):
                raise ArithmeticError('Published exact D8 ratio enclosure did not recover both aggregates')
            amb.append((out_lo,out_hi))
        a,s=net_box(*M,n)
        b,t=net_box(*amb,n)
        limit=[n*F(M[0][0])/((1+n)*F(M[1][1])),n*F(M[0][1])/((1+n)*F(M[1][0]))]
        disparity=[F(amb[1][0])*F(M[0][0])/(F(amb[0][1])*F(M[1][1])),
                   F(amb[1][1])*F(M[0][1])/(F(amb[0][0])*F(M[1][0]))]
        out.append(dict(held_net_D4=a,held_net_D8=b,sign_D4=s,sign_D8=t,
                        critical_inverse_over_forward_change_D8_relative_to_D4=[above_below(limit[0])[0],above_below(limit[1])[1]],
                        observed_inverse_over_forward_change_D8_relative_to_D4=[above_below(disparity[0])[0],above_below(disparity[1])[1]]))
    z=d8['held_net_middle_D8']
    r=out[0]
    if not (max(z[0],r['held_net_D8'][0])<=min(z[1],r['held_net_D8'][1]) and r['sign_D8']==d8['observed_D8_sign']):
        raise ArithmeticError('Independent gross affine form must agree with the original number receipt')
    return out


def run(root,scratch,receipt):
    t=receipt.read_bytes()
    d8=json.loads(t)
    if json.loads(json.dumps(finish(root,scratch),allow_nan=False))!=d8:
        raise ArithmeticError('Both exact D8 middle meshes must pass the original admission first')
    raw=(root/'early-pole-native-d4-clipped-next-band-2026-11-28.json').read_bytes()
    if hashlib.sha256(raw).hexdigest()!=D4_SHA:
        raise ArithmeticError('Expected frozen prior D4 reference')
    d4=json.loads(raw)
    return dict(held_photon_occupation=d8['n'],q=Q,
                moment_labels=['number','scalar_energy','centered_scalar_energy'],
                comparisons=derive(d4,d8),accepted_middle_receipt_sha256=hashlib.sha256(t).hexdigest(),
                scope='Same frozen middle aperture and held probe; observed paired quadrature boxes only, no continuum or physical model claims.')


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    for x in ('root','scratch','receipt'):
        p.add_argument(x,type=Path)
    a=p.parse_args()
    print(json.dumps(run(a.root,a.scratch,a.receipt),indent=2,allow_nan=False))
