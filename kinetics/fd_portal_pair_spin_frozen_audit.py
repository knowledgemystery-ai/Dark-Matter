"""Factorize the retained frozen pair spin-quadrupole effect by direction and lepton."""
import argparse
from functools import lru_cache
from hashlib import sha256
import json
from pathlib import Path

import numpy as np
from scipy.integrate import simpson
from scipy.special import expit

from fd_portal_collisionless_hubble_weight import free_background
from fd_portal_combined_entropy_split_expansion import CombinedExpansion
from fd_portal_lepton_nullcline_cross import PositivePortal, leptons, rule
from fd_portal_qcd_window_switch_off import EOS
from fd_portal_redshifted_shape_vs_fd import PIN
from fd_portal_tabulated_entropy_split_expansion import hubble
from sm_dark_entropy_exchange_reference import StandardModel
from timelike_portal_onsager_coverage_reference import mchi


def spin_removed(T, D, x, endpoint, D0, eta, portal):
    """Compute the signed difference by taking independent angular moments."""
    M, Q, k, W, vi = portal.geometry(max(T, D))
    z, w = rule(portal.orders[2])
    z, w = (z + 1)/2, w/2
    p2w = w * (3*z*z-1)/2
    e0 = Q[..., None]/2
    d = k[..., None]*np.sqrt(vi)[:, None, None]*z/2
    a, b = e0-d, e0+d

    def q(E):
        return np.sqrt(np.maximum((E-mchi)*(E+mchi), 0.))*np.exp(x)/D0

    qa, qb = q(a), q(b)

    def dark(q):
        return expit(eta-np.hypot(mchi,D0*q)/D0)

    def obs(q):
        p = D0*q*np.exp(-endpoint)
        K = p*p/(np.hypot(mchi,p)+mchi)
        return np.stack((np.ones_like(q),K,K*expit(np.log(np.maximum(q,1e-200)/32)/.18)),axis=-1)

    B = (obs(qa)+obs(qb))*((qa<=64.)&(qb<=64.))[..., None]
    fa, fb = dark(qa), dark(qb)
    # Each angular contraction includes the exact occupation and the two-daughter observable.
    Dark = np.stack((np.einsum('ijk,ijkl,k->ijl',(1-fa)*(1-fb),B,p2w),
                     np.einsum('ijk,ijkl,k->ijl',fa*fb,B,p2w)))
    out = np.zeros((len(leptons),2,3))
    for i, m in enumerate(leptons):
        keep = M > 2*m
        vf = 1-4*m*m/M[keep]**2
        d = k[keep, :, None]*np.sqrt(vf)[:, None, None]*z/2
        a, b = (e0[keep]-d)/T, (e0[keep]+d)/T
        v = vi[keep]
        spin = (2/3)*v*vf/(3-v-vf+v*vf/3)
        amplitude = (spin*(1+2*m*m/M[keep]**2)*np.sqrt(vf))[:, None]*W[keep]
        for j, s in enumerate((-1, 1)):
            V = (expit(s*a)*expit(s*b))@p2w
            # Removal flips production; inverse contributes to net with opposite sign.
            out[i,j] = s*np.einsum('ij,ijl->l',amplitude*V,Dark[j,keep])
    return out


def run(eos, restart, comparison):
    for path, pin in ((eos, EOS), (restart, PIN)):
        if sha256(path.read_bytes()).hexdigest() != pin:
            raise ValueError("Exact EoS and held state required")
    _, T0, eta, ld, *_ = json.loads(restart.read_bytes())["live"][-1]
    D0 = np.exp(ld)
    portal = PositivePortal((21,52,40), tail=75.)
    sm = StandardModel(eos)
    chart = CombinedExpansion(sm, portal, 192)
    s0 = sm.state(T0)[2]
    original, terminal = [np.log(s0/sm.state(T)[2])/3 for T in (.0107,.0098)]

    @lru_cache(maxsize=513)
    def source(x):
        T, _, lD = chart.drift_chart([T0,eta,ld],x)
        rho = free_background(x,D0,eta,168,96.)[1]
        return np.exp(3*x)/hubble(sm.state(T)[0],rho)*spin_removed(T,np.exp(lD),x,original,D0,eta,portal)

    rows = []
    for refine in (1, 2, 4):
        parts = []
        for a,b,n in ((0.,original,32),(original,terminal,12)):
            nodes = np.linspace(a,b,2*refine*n+1)
            parts.append(simpson(np.array([source(float(x)) for x in nodes]), x=nodes, axis=0))
        rows.append(dict(refinement=refine, original_by_flavor_and_signed_direction=parts[0].tolist(),
                         continuation_by_flavor_and_signed_direction=parts[1].tolist(),
                         original_total=parts[0].sum(axis=(0,1)).tolist(),
                         terminal_total=(parts[0]+parts[1]).sum(axis=(0,1)).tolist()))
    comp = json.loads(comparison.read_bytes())
    ref = comp["rows"][1]
    dag = np.array([ref["at_original"]["frozen_change"], ref["at_continued_endpoint"]["frozen_change"]])
    reconstruction = np.array([rows[0]["original_total"],rows[0]["terminal_total"]])
    reclosure = float(np.max(abs(reconstruction/dag-1.)))
    if not reclosure < 2e-6:
        raise ArithmeticError(f"Frozen contrasts do not reclose: {reclosure}")
    return dict(scope=__doc__, eos_sha256=EOS, held_restart_sha256=PIN,
                comparison_sha256=sha256(comparison.read_bytes()).hexdigest(),
                lepton_masses_GeV=list(leptons), directions=["production effect","negative inverse effect"],
                observables=ref["columns"], original_x=original, final_x=terminal,
                rows=rows, maximum_relative_difference_from_replay=reclosure)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("eos",type=Path)
    p.add_argument("restart",type=Path)
    p.add_argument("comparison",type=Path)
    a = p.parse_args()
    print(json.dumps(run(a.eos,a.restart,a.comparison),indent=2,allow_nan=False))
