"""Counterpart of the fixed-number test: differential number at fixed total heat."""
import argparse
import gzip
from hashlib import sha256
import json
from pathlib import Path

import numpy as np
from scipy.optimize import brentq

from boost_axis_elastic_heat_reference import integrate, leptons
from fd_portal_differential_reciprocity_reference import integrate as differential
from fd_portal_iso_number_heat_response import PIN, PROBES
from fd_portal_lepton_nullcline_cross import PositivePortal, at_force


def run(path):
    raw = path.read_bytes()
    if sha256(raw).hexdigest() != PIN:
        raise ValueError('Need exact finite-force archive')
    d = {(r['T_SM'],r['ratio']):r['solved']
         for r in json.loads(gzip.decompress(raw))['rows'] if 'solved' in r}
    allrows = []
    for T, ratio in PROBES:
        Td = T*ratio
        modes = []
        for refined in (False, True):
            p = PositivePortal((17,44,32) if refined else (13,36,26),
                               tail=70. if refined else 65.)
            n, cut = (28,40.) if refined else (22,35.)

            def elastic(D,eta):
                return -sum(integrate(T,D,eta,m,n=n,cut=cut) for m in leptons)

            bank = []
            for what in ('heat_eta','combined_heat_eta'):
                combined = what.startswith('combined')
                eta = d[T,ratio][what]
                z, _ = at_force(T,Td,eta,p)
                number_scale, energy_scale = z[:,8:10].sum(axis=0)
                if combined:
                    energy_scale += abs(elastic(Td,eta))
                if energy_scale<=0. or number_scale<=0.:
                    raise ArithmeticError('Need positive smooth secant scales')

                def currents(D,e):
                    v = p.moments(T,D,e)
                    return v[0], v[1]+(elastic(D,e) if combined else 0.)

                def solve(D):
                    e = brentq(lambda x:currents(D,x)[1]/energy_scale,eta-.05,eta+.05,xtol=5e-15)
                    f,q = currents(D,e)
                    if abs(q)/energy_scale>2e-11:
                        raise ArithmeticError('Direct heat root closure')
                    return np.array([e,f/number_scale])

                f, q = currents(Td,eta)
                if abs(q)/energy_scale>1e-8:
                    raise ArithmeticError('Archived finite heat null')
                _, jc, _, _ = differential(p,T,2*eta,1.-T/Td)
                eta_col = 2*jc[:,0]*np.array([1.,T])
                temp_col = jc[:,1]*np.array([1.,T])/ratio
                h = 1.e-6
                if combined:
                    eta_col[1] += (elastic(Td,eta+h)-elastic(Td,eta-h))/(2*h)
                    temp_col[1] += (elastic(Td*np.exp(h),eta)-elastic(Td*np.exp(-h),eta))/(2*h)
                if eta_col[1]<=0.:
                    raise ArithmeticError('Regular branch of zero heat')
                direction = -temp_col[1]/eta_col[1]
                schur = temp_col[0]+eta_col[0]*direction
                pred = np.array([direction,schur/number_scale])
                probes = np.array([(solve(Td*np.exp(h))-solve(Td*np.exp(-h)))/(2*h)
                                   for h in (2.e-5,1.e-5)])
                error = float(np.max(abs(probes[-1]-pred)/np.maximum(abs(pred),1.)))
                convergence = float(np.max(abs(probes[0]-probes[1])/np.maximum(abs(pred),1.)))
                if max(error,convergence)>5e-6:
                    raise ArithmeticError(('Schur derivative did not survive independent root solves',error,convergence))
                bank.append(dict(kind=what,eta=eta,number_rate_over_positive_number_scale=float(f/number_scale),
                                 dark_log_temperature_eta_slope=float(direction),
                                 conditional_number_response=float(pred[1]),
                                 conditional_over_fixed_eta_number=float(schur/temp_col[0]),
                                 direct_errors=[error,convergence]))
            modes.append(bank)
        keys=('number_rate_over_positive_number_scale','dark_log_temperature_eta_slope','conditional_number_response')
        compare = np.array([[[v[k] for k in keys] for v in bank] for bank in modes])
        err = float(np.max(abs(compare[1]-compare[0])/np.maximum(abs(compare[1]),1.)))
        if err>5.e-6:
            raise ArithmeticError(('Heat-null response unresolved across FD quadratures',T,ratio,err,compare))
        allrows.append(dict(T_visible=T,T_ratio=ratio,refinement_error=err,rules=modes))
    return dict(scope='Vacuum FD rate control at zero timelike or combined net energy exchange; no physical thermal history.',
                input_sha256=PIN,results=allrows)


if __name__ == '__main__':
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('path', type=Path)
    print(json.dumps(run(p.parse_args().path),indent=2,allow_nan=False))
