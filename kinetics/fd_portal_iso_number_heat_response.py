"""Validate actual differential heat at fixed zero pair-number flow."""
import argparse
import gzip
from hashlib import sha256
import json
from pathlib import Path

import numpy as np
from scipy.optimize import brentq

from boost_axis_elastic_heat_reference import integrate, leptons
from fd_portal_differential_reciprocity_reference import integrate as differential
from fd_portal_lepton_nullcline_cross import PositivePortal, at_force

PIN = 'b01ec16d8e9f7d9d6b126ebee0d104f8679ca0ed96fe8cbdfc6a201ed60fe52a'
PROBES = ((.05,.8), (.05,1.2), (.3,.8), (.3,1.2), (.6882487043,.8), (.6882487043,1.2))


def run(path):
    raw = path.read_bytes()
    if sha256(raw).hexdigest() != PIN:
        raise ValueError('Need exact finite-force archive')
    d = {(r['T_SM'], r['ratio']): r['solved']['number_eta']
         for r in json.loads(gzip.decompress(raw))['rows'] if 'solved' in r}
    out = []
    for T, ratio in PROBES:
        row = []
        for fine in (False, True):
            p = PositivePortal((17, 44, 32) if fine else (13, 36, 26),
                               tail=70. if fine else 65.)
            nq, cut = (28, 40.) if fine else (22, 35.)
            D = ratio*T
            eta = d[T, ratio]

            def number(Ts, Td, e):
                return float(p.moments(Ts, Td, e)[0])

            def currents(Ts, Td, e):
                a, b = p.moments(Ts,Td,e)[:2]
                q = -sum(integrate(Ts, Td, e, m, n=nq, cut=cut) for m in leptons)
                return np.array([a, b, q])

            z = currents(T,D,eta)
            v, _ = at_force(T,D,eta,p)
            W, M1, M2 = v[:, 8:11].sum(axis=0)
            A = M2-M1*M1/W
            beta = 1/T-1/D
            N = W
            H = M1+abs(z[2])
            if (not min(N,H,A)>0 or abs(z[0])/N>1e-8 or abs(beta*A-z[1])/H>1e-8):
                raise ArithmeticError('Exact number-null finite conditional identity')

            def root(S, B):
                r = brentq(lambda e: number(S,B,e)/N,eta-.05,eta+.05,xtol=7e-15)
                out = currents(S,B,r)
                if abs(out[0])/N>2e-11:
                    raise ArithmeticError('Direct re-solved number root must close')
                return np.r_[r,out]

            rr = []
            _, jac, _, _ = differential(p, T, 2*eta, 1.-T/D)
            mass_units = np.array([1., T])
            exact_eta = 2*jac[:,0]*mass_units
            exact_dark = (T/D)*jac[:,1]*mass_units
            ce = (currents(T,D,eta+1e-6)-currents(T,D,eta-1e-6))/(2e-6)
            ec = float(np.max(abs(ce[:2]/exact_eta-1.)))
            if ec>2e-6:
                raise ArithmeticError('Analytic timelike fugacity response failed a separate centered check')
            ce[:2] = exact_eta
            if ce[0]<=0:
                raise ArithmeticError('Regular branch of finite zero number')
            for mode in ('common','dark_only'):
                def baths(h):
                    return T*np.exp(h if mode=='common' else 0.), D*np.exp(h)
                partial = (currents(*baths(1e-6),eta)-currents(*baths(-1e-6),eta))/(2e-6)
                dc = None
                if mode == 'dark_only':
                    dc = float(np.max(abs(partial[:2]/exact_dark-1.)))
                    if dc>2e-6:
                        raise ArithmeticError('Analytic fixed-visible dark response did not reproduce FD differences')
                    partial[:2] = exact_dark
                slope_eta = -partial[0]/ce[0]
                sensitivities = partial+ce*slope_eta
                prediction = np.r_[slope_eta,sensitivities[1:]/H]
                direct = []
                for h in (2e-5, 1e-5):
                    ss = (root(*baths(h))-root(*baths(-h)))/(2*h)
                    direct.append(np.r_[ss[0],ss[2:]/H])
                err = np.max(abs(direct[-1]-prediction)/np.maximum(abs(prediction),1.))
                refine = np.max(abs(direct[-1]-direct[0])/np.maximum(abs(direct[-1]),1.))
                if max(err,refine)>4e-6:
                    raise ArithmeticError(('Direct root must reproduce Schur derivative',T,ratio,mode,err,refine))
                ref = -beta*A if mode=='common' else A/D
                rr.append(dict(mode=mode,eta_derivative=float(slope_eta),
                               timelike_derivative_over_positive_energy_scale=float(prediction[1]),
                               elastic_derivative_over_positive_energy_scale=float(prediction[2]),
                               total_derivative_over_positive_energy_scale=float(sum(prediction[1:])),
                               fixed_secant_kernel_heat_derivative=float(ref/H),
                               actual_over_frozen_secant=float(sensitivities[1]/ref),
                               conditional_over_fixed_eta_timelike=float(sensitivities[1]/partial[1]),
                               analytic_eta_disagreement=ec, analytic_dark_disagreement=dc,
                               root_derivative_control=[float(err),float(refine)]))
            row.append(dict(refined=fine,eta=eta,beta=beta,timelike_Q=float(z[1]),
                            elastic_Q=float(z[2]),heat_normalizer=float(H),modes=rr))
        def data(z):
            keys=['eta_derivative','timelike_derivative_over_positive_energy_scale','elastic_derivative_over_positive_energy_scale']
            return np.array([[r[k] for k in keys] for r in z['modes']])
        a,b = map(data,row)
        error = float(np.max(abs(a-b)/np.maximum(abs(b),1.)))
        if error>5e-6:
            raise ArithmeticError(('Physical comparison unresolved under quadrature refinement',T,ratio,error,a,b))
        out.append(dict(visible_T=T,ratio=ratio,mesh_error=error,rules=row))
    return dict(scope='Vacuum charged-lepton full-FD heat at zero net number; local finite derivative, not an equilibrium transport law.',
                input_sha256=PIN,tests=out)


if __name__ == '__main__':
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('path',type=Path)
    print(json.dumps(run(p.parse_args().path),indent=2,allow_nan=False))
