"""Compare recorded finite-bin crossing windows and exact direct-flow terminal states."""
import argparse
import gzip
from hashlib import sha256
import json
from pathlib import Path

import numpy as np

from one_to_two_conservative_onset_history import SHA

LATE='20e6b972dedeb4f20ad33043465a167cb62b8164fe3bf4ff5947f6fcde250fa9'
AGES=(.01,.02)
MAX_MEASURE_INTERVAL=100


def parse(path,d=None):
    raw=path.read_bytes()
    b=gzip.decompress(raw) if path.suffix=='.gz' else raw
    h=sha256(b).hexdigest()
    if d is not None and h!=d:raise ArithmeticError('Changed published input reference')
    return json.loads(b),h


def first_bracket(entries,key,test):
    k=next((i for i,r in enumerate(entries) if r[key]>=test),None)
    return [None if k is None or k==0 else entries[k-1]['tGamma'],None if k is None else entries[k]['tGamma']]


def run(source,late_arch,late_receipt,packed=False):
    late,_=parse(late_receipt,LATE)
    out=[]
    for i,f in enumerate(('qE2','split240')):
        x,h=parse(source/(f+'.json'+('.gz' if packed else '')))
        src,h0=parse(late_arch/f'{f}-16000.json.gz',late['results'][i]['records'][-1]['raw_sha256'])
        a=x['history']
        if (x['family']!=f or x['source_sha256']!=SHA[f] or x['matched_clock'][:2]!=list(AGES)
              or [v['step'] for v in a]!=list(range(0,8001,MAX_MEASURE_INTERVAL))
              or len(a)!=81 or a[0]['tGamma']!=AGES[0] or a[-1]['tGamma']!=AGES[1]):
            raise ArithmeticError('Original two-clock finite continuation must match')
        old=src['flow']
        a0=np.asarray(x['terminal_state'])
        if not np.array_equal(a0,np.asarray(old['terminal_state'])):
            raise ArithmeticError('Independent restart must reproduce exactly the direct terminal vector')
        if max(x['energy_reclosure'],old['relative_energy_reclosure'])>2e-8:
            raise ArithmeticError('Exact physical energy check required')
        for v in a:
            if (not 0<v['generated'] or not 0<=v['cold_fraction']<=1 or
                 abs(v['cold_absolute_number']/v['generated']-v['cold_fraction'])>2e-14):
                raise ArithmeticError('Invalid cold mass ledger')
        y=dict(family=f,source_continuation_sha256=h,live_late_reference_sha256=h0,
               exact_terminal_restart_matches_direct=True,
               zero_point_zero_one_cold_absolute_number=a[0]['cold_absolute_number'],
               zero_point_zero_two_cold_absolute_number=a[-1]['cold_absolute_number'],
               relative_energy_reclosure=x['energy_reclosure'],
               cold_share_half_bracket=first_bracket(a,'cold_fraction',.5),
               cold_share_point9_bracket=first_bracket(a,'cold_fraction',.9),
               cold_mass_point001_bracket=first_bracket(a,'cold_absolute_number',.001))
        out.append(y)
    return dict(scope='First sampled crossings in a fixed finite laboratory path; not a physical onset or a continuous bound.',
                sampling_spacing=100*.01/8000,ages=list(AGES),comparisons=out)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('source',type=Path)
    p.add_argument('late_arch',type=Path);p.add_argument('late_receipt',type=Path)
    p.add_argument('--packed',action='store_true')
    print(json.dumps(run(**vars(p.parse_args())),indent=2,allow_nan=False))
