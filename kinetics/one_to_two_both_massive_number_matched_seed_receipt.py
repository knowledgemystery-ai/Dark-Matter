"""Compare number-matched .95 histories with their .95 zero-mu and .99 controls."""
import argparse
from hashlib import sha256
import json
from pathlib import Path

import numpy as np

from one_to_two_both_massive_number_matched_seed import MatchedSeedClosed,signature,run as orbit

Y='2026-11-29'
PINS=('086632d423b42cb5f9f70b6466de938e02d199c0258db34a0cce8d85285b063b',
      'be6274e33188ca2b64ccd6bfd9433385ac64e88c70b51fb98a8ff020be6185b0',
      '8610eed8482e7cee92869a21236ee2c3bbf6970a568b4de82bc35212af484689')


def rd(p,pin=None):
    b=p.read_bytes();h=sha256(b).hexdigest()
    if pin is not None and h!=pin:raise ArithmeticError('Same earlier seed comparison')
    return json.loads(b),h


def run(path,reference):
    h=rd(reference/f'one-to-two-both-massive-fixed-flow-{Y}.json',PINS[0])[0]['cases'][1]['rows']
    c=rd(reference/f'one-to-two-both-massive-closed-{Y}.json',PINS[1])[0]['rows'][1]['cases']
    s=rd(reference/f'one-to-two-both-massive-seed-temperature-flow-{Y}.json',PINS[2])[0]['temperatures'][1]['cases']
    a=MatchedSeedClosed();k=a.k;n=k.nq;proof=orbit('held',0,path)
    z0,hh=rd(path/'static.json')
    if proof!=z0:raise ArithmeticError('Retain exact discrete-number and strict cold-event witness')
    out=[]
    for mode,reference95 in zip(('held','closed'),s,strict=True):
        rows=[]
        for i,steps in enumerate((8000,16000)):
            z,d=rd(path/f'{mode}-matched95-n{steps}.json');id=z['identity'];y=np.asarray(z['state']);x,v=z['clocks']
            if (id['fitted_seed']!=k.fit or (id['steps'],id['mode'])!=(steps,mode)
                or id['event_sha256']!=signature(k) or not np.isfinite(y).all() or y.min()<0
                or y[n:].max()>1 or [x['tGamma'],v['tGamma']]!=[.01,.02]):
                raise ArithmeticError('Match exact initial number and event table')
            if mode=='held':
                r=k.event(y)[0];N,K,E=k.moments(y-k.seed());err=abs(N-K)
                base=h[i]['clocks'][-1];prev=base['N']
            else:
                r=a.event(y)[0];N,K,P,E=a.balances(y-a.seed())
                err=max(abs(N+P),abs(K+P),abs(E))
                base=c[i]['rows'][-1]['closed'];prev=base['scalar_N']
            if max(err,abs(float(N)-v['N']),abs(float(sum(r[k.qphi<.003]))-v['rates']['net_cold']))>3e-12:
                raise ArithmeticError('Endpoint independent cold/event ledger')
            late95=reference95['rows'][i]['clocks'][-1]
            rows.append(dict(steps=steps,raw_sha256=d,clocks=z['clocks'],
                     matched_vs_zero_mu95_bulk=N/late95['N'],matched_vs_99_zero_mu_bulk=N/prev,
                     matched_vs_zero_mu95_cold=v['cold_N_q003']/late95['cold_N_q003'],
                     matched_vs_99_zero_mu_cold=v['cold_N_q003']/base['cold_N_q003']))
        out.append(dict(mode=mode,cases=rows))
    return dict(scope='Same initial discrete fermion number; changed temperature, shape and energy. No physical seed claim.',
                fit=k.fit,static_raw_sha256=hh,reference_receipts=list(PINS),cases=out)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('path',type=Path);p.add_argument('reference',type=Path)
    print(json.dumps(run(**vars(p.parse_args())),indent=2,allow_nan=False))
