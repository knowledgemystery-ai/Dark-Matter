"""Summarize verified full-prefix width branches on two original step sizes."""
import argparse
from hashlib import sha256
import json
from pathlib import Path

from one_to_two_both_massive_width_clock import START,width


def run(path):
    out=[]
    for mode in ('held','closed'):
        cases=[]
        for steps in (8000,16000):
            b=(path/f'{mode}-n{steps}.json').read_bytes();a=json.loads(b)
            if (a['mode']!=mode or a['steps']!=steps or not a['exact_terminal_bitwise']
                or a['exact_checkpoint_sha256']!=START[mode,steps]):
                raise ArithmeticError('Exact held or closed replay identity')
            for sg,c in zip((1,-1),a['cases'],strict=True):
                w=width(.05,sg)
                if c['width_ratio']!=w:raise ArithmeticError('Assigned width convention')
                for t,r in zip((.01,.02),c['clocks'],strict=True):
                    if r['t_reference']!=t or abs(w*t-r['t_actual'])>1e-16 or                        not 0<r['partial_step']<=.02/steps*(1+1e-10):
                        raise ArithmeticError('Independent exact noninterpolated requested clock')
            cases.append(dict(raw_sha256=sha256(b).hexdigest(),**a))
        a,b=cases
        ds=max(abs(y[k]/x[k]-1) for c,d in zip(a['cases'],b['cases'],strict=True)
               for x,y in zip(c['clocks'],d['clocks'],strict=True) for k in ('N','cold_N_q003'))
        if ds>1e-5:raise ArithmeticError('Clock count sensitivity gate')
        out.append(dict(mode=mode,time_refinement_count_error=ds,replays=cases))
    return dict(scope='Two illustrative fixed-coupling width clocks at fixed fermion .9, not physical absolute widths.',
                cases=out)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('path',type=Path)
    print(json.dumps(run(**vars(p.parse_args())),indent=2,allow_nan=False))
