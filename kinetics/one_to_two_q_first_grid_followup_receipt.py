"""Analyze either a finer receiver or the fixed-node G150 crossed control."""
import argparse
import json
from pathlib import Path

from one_to_two_q_first_frozen_node_probe import event_digest, project
from one_to_two_q_first_geometry_fixture import build
from one_to_two_q_first_receiving_flow_receipt import CUTS, PROBE, measures, rd

GRID = 'f56068612c53e1f2b30df7ca89a58f78e01c63f25bb49970cf7d35b0220f261a'
STATIC_FIXED = '4e6c5044d598abcd3e9ea2cbf9b333018e46b860a79dfa5351b449d3a2cf1398'


def run(kind,root,grid_receipt,initial_static,packed=False):
    earlier,_ = rd(grid_receipt,GRID)
    base = {x['receiving_shells']:x['clocks'][-1]['generated'] for x in earlier['charts']}
    if kind=='finer':
        k=build(2,receiving_n=360)
        s,_=rd(initial_static,PROBE)
        ref=next(x for x in s['receiving_shell_comparison'] if x['receiving_shells']==360)
        if not ref['passes_3e_minus_5_cold_source_screen']:
            raise ArithmeticError('Refuse an unscreened receiving chart')
        name=lambda step:f's360-n{step}.json'
    else:
        s,_=rd(initial_static,STATIC_FIXED)
        anchor=build(2,receiving_n=240)
        ref=s['anchors'][0]
        k=project(anchor,150)
        h=event_digest(k)
        if h!=ref['exact_event_sha256']:
            raise ArithmeticError('Both fixed anchor and remapped event digest must match exactly')
        name=lambda step:f'G240-anchor-G150-receiver-n{step}.json'
    rows=[]
    for step in (8000,16000):
        z,d=rd(root/(name(step)+('.gz' if packed else '')))
        if kind=='finer':
            if ((z['receiving_shells'],z['qE_order'],z['positive_events'])!=(360,2,ref['positive_qE_samples'])
                or z['static_gates']!=ref['static_moment_gates'] or z['cold_source_relative_error']!=ref['initial_cold_source_rel_error']):
                raise ArithmeticError('Finer chart raw metadata does not match published source admission')
        else:
            t=next(x for x in ref['receiving_comparison'] if x['receiving_shells']==150)
            if ((z['receiving_shells'],z['anchor_shells'],z['positive_events'],z['exact_event_sha256'])!=(150,240,len(k.wp),h)
                or z['static_gates']!=t['static_moment_gates']):
                raise ArithmeticError('Fixed-node crossed control lacks expected identity and static gates')
        rows.append(measures(k,step,z['flow'],d))
    new=rows[-1]['generated']
    out=dict(kind=kind, tested_receiving_shells=k.nq,tGamma=.02,xi=.99,q_cuts=list(CUTS),
             exact_base_receiving_receipt=GRID,clocks=rows,
             relative_number_timestep_change=abs(rows[0]['generated']/new-1.))
    if kind=='finer':
        out.update(relative_generated_change_from_240=new/base[240]-1.,
                   relative_number_grid_spread=1.-min(new,*base.values())/max(new,*base.values()),
                   finer_difference_vs_previous_step_abs=abs(new-base[240])/abs(base[240]-base[180]))
    else:
        out.update(exact_anchor_digest=h,
                   relative_change_from_adaptive_nodes_at_fixed_150=new/base[150]-1.,
                   relative_change_from_240_to_150_at_fixed_nodes=new/base[240]-1.)
    return out


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('kind',choices=('finer','fixed'))
    for n in ('root','grid_receipt','initial_static'):p.add_argument(n,type=Path)
    p.add_argument('--packed',action='store_true')
    print(json.dumps(run(**vars(p.parse_args())),indent=2,allow_nan=False))
