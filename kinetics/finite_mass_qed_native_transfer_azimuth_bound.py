"""An exact-rational angular Fourier-alias envelope for the frozen fine pole."""
import argparse
from fractions import Fraction as F
from hashlib import sha256
import json
from math import comb, inf, nextafter, sqrt
from pathlib import Path

from finite_mass_qed_timelike_pole_batched_absorption_reference import load,pole

RHO=F(77,200)
RBAR=2*RHO/(1+RHO**2)
DEGREE=8
K_LO,K_HI=F('0.001499999'),F('0.001500001')
W_LO,W_HI=F('0.00230419'),F('0.00230421')
DAUGHTER_MIN=F('0.002999999')
TARGET=F(3,100000)


def envelope(n):
    # Difference between the full even midpoint rule and the exact phi mean,
    # divided by the exact nonnegative spin mean (zero identically is exact).
    if type(n) is not int or n<=2*DEGREE or n%2:
        raise ValueError('An even full midpoint order greater than 2*degree is required')
    l=n-DEGREE
    def term(k):
        return comb(k+l+3,3)*comb(k+3,3)*RHO**(2*k+l)
    j=16
    tail_k=RHO**2 * F(j+l+4,j+l+1)*F(j+4,j+1)
    tail_l=RHO * F(l+4,l+1)
    if max(tail_k,tail_l)>=1:
        raise ArithmeticError('The exact geometric majorants must decay')
    sum_l0=sum(term(k) for k in range(j))+term(j)/(1-tail_k)
    return 2*(1+RBAR)**4*(1+RHO**2)**4*sum_l0/(1-tail_l)


def run(root):
    # Bound from a rational outward box that must contain the native pole,
    # momentum and daughter mass, not rounding a square-root comparison.
    k=.0015
    _,ch,_=load('fine')
    w,_=pole(ch,'T',k)
    C=(W_HI**2-K_LO**2)/2
    D=W_LO**2-(C/DAUGHTER_MIN)**2
    if not (K_LO<=F(k)<=K_HI and W_LO<=F(w)<=W_HI and F(ch[1].m)>=DAUGHTER_MIN
            and W_LO*DAUGHTER_MIN>C and D>0 and K_HI**2<RBAR**2*D
            and K_HI**2<RBAR**2*W_LO**2):
        raise ArithmeticError('Exact upper ratio prerequisite failed for the frozen native fine pole')
    orders=(18,20,22,24,26,28,30,32,34,36,40,48)
    rows=[]
    for n in orders:
        u=envelope(n)
        fu=nextafter(float(u),inf)
        if F(fu)<=u:
            raise ArithmeticError('Displayed upper bound must be rounded up')
        rows.append(dict(azimuth_order=n,upper_relative_alias_bound=fu,
                         certifies_azimuth_below_3e_minus_5=u<TARGET))
    first=min(r['azimuth_order'] for r in rows if r['certifies_azimuth_below_3e_minus_5'])
    files=[root/f'fine-transfer-bridge-{i}.jsonl.gz' for i in (0,1)]
    return dict(grid='native fine',k=k,omega=w,daughter_mass=ch[1].m,
                charged_propagator_common_amplitude_over_center_upper=str(RBAR),
                fourier_radius_parameter_upper=str(RHO),
                conservative_propagator_ratio_limits=[K_HI/float(W_LO),K_HI/sqrt(D)],
                degree_upper_bound=DEGREE,rows=rows,first_recorded_order_below_3e_minus_5=first,
                anchor_archive_hashes=[sha256(f.read_bytes()).hexdigest() for f in files],
                scope='Exact-arithmetic azimuth midpoint truncation only for this pole, relative to a nonnegative angular kernel mean. Not a bound for floating error, signed net, radial/cosine/q quadrature, or a full bridge result.')


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('root',type=Path)
    a=p.parse_args()
    print(json.dumps(run(a.root),indent=2,allow_nan=False))
