"""Worst independent-bin perturbation preserving a declared scalar histogram mass."""
import argparse
from fractions import Fraction as F
from hashlib import sha256
import json
from math import nextafter
from pathlib import Path

from early_pole_native_d8_affine_profile_region import signed
from early_pole_native_d8_bin_redistribution_exact import loss_envelope, independent_vertex_loss


def solve(bins,rows,moments):
    I=[i for i,_,_ in bins]
    raw=[(b**3-a**3)/3 for _,a,b in bins]
    w=[v/sum(raw) for v in raw]
    limits=[]
    for label,g,m in rows:
        if label['moment'] not in moments:
            continue
        v=[g.get(i,F(0)) for i in I]
        d,arm,tau=loss_envelope(v,w)
        if independent_vertex_loss(v,w)!=d or m<=0 or not 0<=d<=sum(map(abs,v)):
            raise ArithmeticError('Incomplete exact coherent and independent box comparison')
        free=sum(map(abs,v))
        if sum(x*y for x,y in zip(arm,w,strict=True)):
            raise ArithmeticError('Conserved exact scalar-bin mass changed')
        radius=m/d if d else None
        if radius is not None and m+radius*sum(a*b for a,b in zip(v,arm,strict=True)):
            raise ArithmeticError('Reported endpoint does not reach the exact limiting face')
        limits.append((radius,m/free if free else None,
                       dict(label=label, nominal_worst_signed_margin=str(m),
                            signed_gradients=list(map(str,v)), balanced_unit_box_loss=str(d),
                            independently_shifted_unit_box_loss=str(free),
                            balanced_unit_box_worst_direction=list(map(str,arm)),weighted_dual_slope=str(tau))))
    bound=min((t for t,_,_ in limits if t is not None),default=F(1))
    free_bound=min((t for _,t,_ in limits if t is not None),default=F(1))
    radius=min(bound,F(1))
    free_radius=min(free_bound,F(1))
    if free_radius>radius:
        raise ArithmeticError('Adding exact conservation cannot reduce the safe radius')
    witnesses=[]
    for t,_,d in limits:
        if t==radius:
            witnesses.append(dict(label=d['label'],relative_perturbation_at_face=
                                  [str(F(z)*t) for z in d['balanced_unit_box_worst_direction']]))
    return dict(moment_indices=moments,
                balanced_open_radius_exact=str(radius), independent_open_radius_exact=str(free_radius),
                balanced_safe_binary_example=nextafter(float(radius),0.),
                independent_safe_binary_example=nextafter(float(free_radius),0.),
                balanced_limiting_witnesses=witnesses,
                independent_limiting_constraints=[d['label'] for _,t,d in limits if t==free_radius],
                exact_normalized_mass_weights=list(map(str,w)),
                constraints=[dict(c, balanced_exact_face_radius=str(t) if t is not None else None,
                                  independent_exact_face_radius=str(free) if free is not None else None)
                             for t,free,c in limits])


def run(root,below,middle,core,affine):
    got=[]
    baseline=signed(root,below,middle,core,exact_bin_sink=lambda x,y: got.append((x,y)))
    archived=affine.read_bytes()
    if json.dumps(baseline,indent=2,allow_nan=False).encode()+b'\n'!=archived or len(got)!=1:
        raise ArithmeticError('The full affine archive must reproduce before extracting exact per-bin gradients')
    bins,rows=got[0]
    if len(bins)!=6 or len(rows)!=27:
        raise ArithmeticError('Expected the complete declared six-bin, three-interval pair')
    exact=[solve(bins,rows,j) for j in ([0],[0,1,2])]
    for rec,old in zip(exact,baseline['observed_affine_region_closures'],strict=True):
        lo,hi=old['strict_u_at_zero_s']
        if abs(float(F(rec['independent_open_radius_exact']))-min(1-lo,hi-1))>1e-15:
            raise ArithmeticError('Monotone occupation box must reclose the independent constant corridor')
    return dict(scope='Relative, piecewise-constant perturbation in exactly six touched reference scalar bins; conserve the finite q^2 dq weighted occupation of those bins only. Kernel signs tested only on the three retained apertures of the paired numerical charts. No equilibrium, evolution, or whole-distribution inference.',
                affine_reference_sha256=sha256(archived).hexdigest(),held_n=baseline['held_n'],
                exact_scalar_bins=[dict(index=i,q=[str(a),str(b)]) for i,a,b in bins],
                sign_robustness=exact)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    for x in ('root','below','middle','core','affine'):
        p.add_argument(x,type=Path)
    a=p.parse_args()
    print(json.dumps(run(**vars(a)),indent=2,allow_nan=False))
