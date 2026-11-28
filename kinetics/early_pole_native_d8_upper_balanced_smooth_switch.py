"""Conserve one exact finite geometric occupation moment in the switch witness."""
import argparse
from fractions import Fraction as F
import json
from pathlib import Path

from early_pole_native_d8_planned_upper_real import digest
from early_pole_native_d8_upper_switch_profile import KNOTS,TUBE,profile,run as replay

PRIOR_SHA='68f9963572b7aa2bc65fe1c0968c759e2636f6ceee160a67fba6362725241234'
BUMP=[(F('1.32e-5'),F(0)),(F('1.35e-5'),F(1)),(F('1.38e-5'),F(0))]


def moment(knots,power=2):
    if any(a>=b for (a,_),(b,_) in zip(knots[:-1],knots[1:],strict=True)):
        raise ArithmeticError('Strictly ordered exact piecewise cubic support required')
    y=F(0)
    for (a,u),(b,v) in zip(knots[:-1],knots[1:],strict=True):
        w=b-a
        coeff={0:[F(1)],2:[a*a,2*a*w,w*w]}[power]
        y+=w*sum(c*d/(i+j+1) for i,c in enumerate(coeff)
                 for j,d in enumerate([u,0,3*(v-u),-2*(v-u)]))
    return y


def shape(q,knots):
    for (a,u),(b,v) in zip(knots[:-1],knots[1:],strict=True):
        if a<=q<=b:
            t=(q-a)/(b-a)
            return u+(v-u)*t*t*(3-2*t)
    return F(0)


def run(root,signed,witness):
    b=witness.read_bytes()
    if digest(b)!=PRIOR_SHA or json.loads(b)!=replay(root,signed):
        raise ArithmeticError('Require the previous exact smooth-switch archive to replay')
    y=TUBE*moment(KNOTS)
    c=-y/moment(BUMP)
    if not (0<abs(c)<TUBE and KNOTS[-1][0]<BUMP[0][0] and BUMP[-1][0]<F('0.000015') and y+c*moment(BUMP)==0):
        raise ArithmeticError('Whole held perturbation must strictly stay in tube and conserve q^2 occupation')
    rec=replay(root,signed,lambda q:profile(q)+c*shape(q,BUMP))
    prior=json.loads(b)
    out=[]
    for a,v in zip(rec['sampled_meshes'],prior['sampled_meshes'],strict=True):
        if a['common_smooth_witness']!=v['common_smooth_witness']:
            raise ArithmeticError('The distant balancing correction cannot change the original witness switches')
        out.append(dict(mesh=a['mesh'],original_net=a['old_net'],
                        unconstrained_witness_net=v['smooth_witness_net'],conserved_witness_net=a['smooth_witness_net'],
                        switches=a['common_smooth_witness']['changes']))
    return dict(scope='Exact geometric q^2 dq occupation balance of a common held smooth perturbation over the previously accepted upper aperture only; no evolution, physical or continuum inference.',
                original_profile_sha256=PRIOR_SHA,shared_bump_knots=[[str(a),str(b)] for a,b in BUMP],
                fractional_bump_height=str(c),fractional_bump_height_display=float(c),relative_amplitude_cap=str(TUBE),
                original_geometric_q2_change_per_n0=str(y),balanced_net_geometric_q2_change_per_n0='0',by_mesh=out)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    for k in ('root','signed','witness'):
        p.add_argument(k,type=Path)
    print(json.dumps(run(**vars(p.parse_args())),indent=2,allow_nan=False))
