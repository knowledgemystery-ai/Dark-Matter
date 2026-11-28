"""Prepare a guarded candidate checkpoint; do not populate until every canary passes."""
import argparse
import hashlib
import json
from pathlib import Path

from finite_mass_qed_native_transfer_axis_probe import setup
from finite_mass_qed_native_transfer_three_azimuth_canary import N,three_node
from finite_mass_qed_native_transfer_three_azimuth_receipt import summarize

TARGET_BAND=(.0015,.004)
TARGET_PANELS=234


def plan(root, controls, order, width):
    if order not in (1,2) or not 1<=width<=32:
        raise ValueError('Use one observed outer refinement and short disjoint shards')
    verified=summarize(root,controls,True)
    _,ch,_=setup(root,2)
    rows=[]
    for start in range(0,TARGET_PANELS,width):
        stop=min(TARGET_PANELS,start+width)
        rows.append(dict(start=start,stop_exclusive=stop))
    rules=((4,8,8),(6,12,12))
    return dict(stage='candidate only; original full stock quadrature stays independent',
                scope=TARGET_BAND,grid='fine',native_parent_mass=ch[0].m,native_daughter_mass=ch[1].m,
                total_panels=TARGET_PANELS,outer_rule=rules[order-1],
                effective_azimuth=N,heavy_azimuth_nodes_reflected=3,
                canary_receipt_hashes=[v['source_receipt_sha256'] for v in verified['comparisons']],
                candidate_kernel_sha256=hashlib.sha256(Path(three_node.__code__.co_filename).read_bytes()).hexdigest(),
                deterministic_disjoint_shards=rows)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('root',type=Path)
    p.add_argument('control_receipt_dir',type=Path)
    p.add_argument('order',type=int,choices=(1,2))
    p.add_argument('shard_width',type=int)
    a=p.parse_args()
    print(json.dumps(plan(a.root,a.control_receipt_dir,a.order,a.shard_width),indent=2,allow_nan=False))
