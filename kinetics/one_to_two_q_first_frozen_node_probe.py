"""Test pure receiving projection at fixed, independently anchored q/E nodes."""
import argparse
import json
from hashlib import sha256

import numpy as np
from scipy.special import expit

from one_to_two_entropy_angle_initial_ray import observe
from one_to_two_q_first_frozen_seed import peak, spontaneous
from one_to_two_q_first_geometry_fixture import build

ANCHORS = {240: 81046, 480: 318056}
TARGETS = (150, 180, 240, 360, 480)
EVENT_ARRAYS = ('qphi', 'qchi', 'parentE', 'parent_fermi', 'rateprefactor')


def event_digest(k):
    h = sha256()
    for attr in EVENT_ARRAYS:
        h.update(np.asarray(getattr(k, attr), dtype='<f8').tobytes())
    return h.hexdigest()


def project(anchor, shells):
    if shells == anchor.nq:
        return anchor
    k = type(anchor)(shells, 240, 120)
    for field in EVENT_ARRAYS:
        setattr(k, field, getattr(anchor, field))
    k.ip, k.wp = k._interp_weights(k.qphi)
    k.ic, k.wc = k._interp_weights(k.qchi)
    return k


def compare(anchor, points):
    a = build(2, receiving_n=anchor)
    if len(a.qphi)!=points or np.any(a.rateprefactor<=0):
        raise ArithmeticError('Independent positive q/E order-two anchor changed')
    h = event_digest(a)
    r = spontaneous(.99, .001)
    expected = peak(.99)
    rows=[]
    for shells in TARGETS if anchor==480 else TARGETS[:-1]:
        k = project(a, shells)
        d = event_digest(k)
        m = k.qphi<.001
        direct_source = float(np.sum((k.rateprefactor*k.parent_fermi*expit(k.qchi/.99))[m]))
        if d!=h or abs(direct_source/r-1)>3e-5:
            raise ArithmeticError('Direct support and seed-independent integration arrays must be bitwise fixed')
        g = k.gate()
        p = observe(k)
        rows.append(dict(receiving_shells=shells, unchanged_event_sha256=d, static_moment_gates=g,
                         direct_cold_source_before_receiving=direct_source, direct_source_rel_error=direct_source/r-1,
                         relative_uniform_ray_peak_height=p['peak_gain_per_occupation']/expected['rate_per_rest_decay']-1,
                         uniform_scalar_ray=p))
    return dict(anchor_receiving_shells=anchor, same_positive_qE_samples=len(a.qphi),
                exact_event_sha256=h, continuous_reference=expected, receiving_comparison=rows)


def run():
    return dict(scope='Within each anchor, common q/E event positions and weights; change receiving bins, deposition and fermion reconstruction only. Static, no finite integration.',
                anchors=[compare(a,n) for a,n in ANCHORS.items()])


if __name__=='__main__':
    argparse.ArgumentParser(description=__doc__).parse_args()
    print(json.dumps(run(),indent=2,allow_nan=False))
