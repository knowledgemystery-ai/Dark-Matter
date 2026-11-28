"""Validate, or once repair, the exact cap witness for three held matrices."""
import argparse
from fractions import Fraction as F
from hashlib import sha256
import json
from math import inf,nextafter
from pathlib import Path

from fd_portal_entropy_held_cap_envelope import convert
from fd_portal_entropy_joint_matrix_margin import DATE,MATRIX_SHA
from fd_portal_entropy_third_held_view import evaluate,ENVELOPE,INVERSE


def cap(x,w):
    return max(2*sum(w)*abs(a-b)/(u+v) for a,b,u,v in zip(x[:-1],x[1:],w[:-1],w[1:],strict=True))


def passes(z):
    return all(v['strict'] for v in z['independently_verified_strict_certificate_by_view'])


def witness(rows,old,anchor,w,area,rho,minimum):
    if not (min(old)>=0 and max(old)<=1 and min(anchor)>=0 and max(anchor)<=1):
        raise ArithmeticError('One same eight-dimensional held box must apply')
    if any(sum(z*x for z,x in zip(w,t,strict=True))>area for t in (old,anchor)):
        raise ArithmeticError('Old and alternative exact clock budgets must remain unchanged')
    old_test=evaluate(rows,old,rho)
    if passes(old_test):
        p,q=F(0),F(0)
        x=old
        cert=old_test
    else:
        if not passes(evaluate(rows,anchor,rho)):
            raise ArithmeticError('No full-three-view alternate upper anchor at prescribed clock and margin')
        p,q=F(0),F(1)
        x=anchor
        cert=evaluate(rows,anchor,rho)
        for _ in range(65):
            t=(p+q)/2
            d=[(1-t)*u+t*v for u,v in zip(old,anchor,strict=True)]
            v=evaluate(rows,d,rho)
            if passes(v):
                q,x,cert=t,d,v
            else:
                p=t
    hi=cap(x,w)
    cost=sum(a*b for a,b in zip(w,x,strict=True))
    if not minimum<=hi<=cap(anchor,w) or cost>area or not passes(cert):
        raise ArithmeticError('Three-view confirmatory solution violates a preserved certified constraint')
    return dict(exact_cap_enclosure=[minimum,hi],cap_enclosure_display=[nextafter(float(minimum),-inf),nextafter(float(hi),inf)],
                previous_witness_still_strict_all_three=passes(old_test),mixing_amount_enclosure=[p,q],
                exact_three_view_clock_spend=cost,certified_selected_controls=x,
                known_two_view_lower_bound_inclusion=True,exact_new_evaluation=cert)


def run(baseline,envelope,inverse,finer):
    a,b,c,e=map(Path.read_bytes,(baseline,envelope,inverse,finer))
    if [sha256(t).hexdigest() for t in (a,b,c)]!=[MATRIX_SHA,ENVELOPE,INVERSE]:
        raise ArithmeticError('Use only the three exact earlier held optimization receipts')
    X,A,I,N=map(json.loads,(a,b,c,e))
    if [N[k] for k in ('old_matrix_sha256','clock_envelope_sha256','prior_minimum_cap_sha256')]!=[MATRIX_SHA,ENVELOPE,INVERSE]:
        raise ArithmeticError('Third independently integrated receipt must have exactly the same controls and interval provenance')
    (Y,)=N['third_view']['rows']
    C=[*X['rows'],Y]
    if any(t['exact_binary_widths']!=Y['exact_binary_widths'] for t in C):
        raise ArithmeticError('All three exact integrations must have identical area weights')
    w=[F(float(t)) for t in Y['exact_binary_widths']]
    rho=F(I['required_margin'])
    old=list(map(F,I['strict_shared_control']))
    area=F(A['exact_clock_ceiling'])
    fallback=[]
    for c0 in (14,16):
        z=next(t for t in A['exact_knots'] if F(t['cap'])==c0)
        x=list(map(F,z['anchor']))
        if passes(evaluate(C,x,rho)):
            fallback=x
            break
    if not fallback:
        raise ArithmeticError('No tested fallback cap gives a strict all-three-view target at the same area')
    t=witness(C,old,fallback,w,area,rho,F(I['bound_exact'][0]))
    return convert(dict(scope='Minimum cap bracket on three separately archived finite numerical held matrix calculations only. Keeps the original area and target. No physical EOS, numerical continuum error or arbitrary profile claim.',
                        **t,baseline_sha256=MATRIX_SHA,third_independently_integrated_receipt_sha256=sha256(e).hexdigest(),
                        input_target_margin=rho,original_common_clock_area=area))


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    for k in ('baseline','envelope','inverse','finer'):
        p.add_argument(k,type=Path)
    print(json.dumps(run(**vars(p.parse_args())),indent=2,allow_nan=False))
