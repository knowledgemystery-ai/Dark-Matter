"""Compare the three receiving grids with exact original G240 flow anchors."""
import argparse
from hashlib import sha256
import json
from pathlib import Path

import numpy as np

from one_to_two_both_massive_conservative import BothMassive,admit
from one_to_two_both_massive_grid_cross import BothMassiveGrid
from one_to_two_both_massive_receipt_guard import validate_retained_clocks

PIN='086632d423b42cb5f9f70b6466de938e02d199c0258db34a0cce8d85285b063b'


def run(path,reference):
    b=reference.read_bytes()
    if sha256(b).hexdigest()!=PIN:raise ArithmeticError('Use the retained G240 exact two-mass reference')
    res=[]
    for u,r in zip((.001,.05),json.loads(b)['cases'],strict=True):
        a=BothMassive(u);c=BothMassiveGrid(u,240)
        for attr in ('phi_energy','chi_energy','parentE','qphi','rateprefactor','ip','ic','wp','wc'):
            if not np.array_equal(getattr(a,attr),getattr(c,attr)):
                raise ArithmeticError('Regenerating the G240 construction must match every original array')
        rows=[]
        for n in (180,360):
            k=BothMassiveGrid(u,n);st=admit(k);y0=k.seed();cases=[]
            for steps,h in zip((8000,16000),r['rows'],strict=True):
                raw=(path/f'u{u}-g{n}-n{steps}.json').read_bytes()
                x=json.loads(raw);v=np.asarray(x['terminal_state']);cs=x['clocks']
                if (x['admission']!=st or x['steps']!=steps or x['identity']['receivers']!=n
                    or x['scalar_over_M']!=u or v.shape!=(2*n,) or not np.isfinite(v).all()
                    or min(v)<0 or max(v[n:])>1 or [c['tGamma'] for c in cs]!=[.01,.02]):
                    raise ArithmeticError('Actual dual daughter chart state and finite clocks')
                validate_retained_clocks(k,v,cs)
                N,D,E=k.moments(v-y0)
                f,_,_=k.event(v)
                now=cs[-1]
                if (max(abs(N-D),abs(N-now['N']),abs(float(sum(f))-now['total_N_rate']),
                    abs(float(sum(f[k.qphi<.003]))-now['direct_cold_rate_q003']))>3e-12
                    or max(c['ledger_relative_over_gross'] for c in cs)>2e-8):
                    raise ArithmeticError('Recheck terminal numbers and signed rates without trusting reductions')
                cases.append(dict(steps=steps,raw_sha256=sha256(raw).hexdigest(),clocks=cs,
                      late_N_relative_to_G240=now['N']/h['clocks'][-1]['N']-1,
                      late_cold_relative_to_G240=now['cold_N_q003']/h['clocks'][-1]['cold_N_q003']-1,
                      relative_cold_change=now['cold_N_q003']/cs[0]['cold_N_q003']-1))
            drift=max(abs(q[key]/p[key]-1) for p,q in zip(cases[0]['clocks'],cases[1]['clocks'],strict=True)
                      for key in ('N','cold_N_q003'))
            if drift>1e-3:raise ArithmeticError('Both time levels must resolve the retained numbers')
            rows.append(dict(receivers=n,events=st['events'],largest_time_difference_in_count=drift,cases=cases))
        res.append(dict(scalar_over_M=u,receivers=rows))
    return dict(scope='Regenerate both geometry and receiving points on G180 and G360; neither is a continuum limit.',
                g240_exact_receipt_sha256=PIN,dual_mass_cases=res)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('path',type=Path);p.add_argument('reference',type=Path)
    print(json.dumps(run(**vars(p.parse_args())),indent=2,allow_nan=False))
