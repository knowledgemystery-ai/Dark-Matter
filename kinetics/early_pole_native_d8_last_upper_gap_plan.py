"""Geometry for the last unmeasured interval before the exact D8 upper aperture."""
import argparse
import json
from pathlib import Path
from tempfile import TemporaryDirectory

from early_pole_endpoint_cold_targeted_patch_join import merge
from early_pole_endpoint_continuum_cold_band_pilot import run as stock
from early_pole_endpoint_continuum_cold_band_receipt import read
from early_pole_endpoint_fine_d4_cold_continuum_ladder import unpacked_hash
from early_pole_native_cold_cross_factors import DATE, read as read_card
from early_pole_native_d2_exact_partition import prepare
from early_pole_native_d4_exact_partition import selected
from early_pole_native_d8_8to10_plan import h
from early_pole_native_d8_upper_exact_d2d4_reference import plan, prep, Q as UPPER

LAST_810_PLAN_SHA='7dfdb8f7589605966ac4037855fcc33d8a9c23e6c135423938d8c3c8b8c5f993'
UPPER_OLD_SHA='abdd5c4694538c08072b20d204e4d6e3ceb7749ef5a9aeb8852136a16cbc3fa3'
SPAN=[1e-5,UPPER[0]]


def exact_path(candidates):
    """Accept exactly one complete archive path; ignore parents crossing the endpoints."""
    paths={SPAN[0]:[[]]}
    for (a,b),r in sorted(candidates.items()):
        for path in paths.get(a,[]):
            p=paths.setdefault(b,[])
            if len(p)>1:
                break
            p.append(path+[r])
    end=paths.get(SPAN[1],[])
    if len(end)!=1 or not end[0]:
        raise ArithmeticError('Need precisely one full accepted path, without rebinning or an inferred fragment')
    return end[0]


def older(root,k,m,work,receipt,selected_rows_sink=None):
    work=work/f"mesh{m}"
    work.mkdir()
    # Rebuild a chart with old lower cuts via its accepted merge. The separate
    # upper cut crossed a different parent, so its left child can fill this band.
    left,original,patch,right,right_meta,n=prepare(root,root/f'd2-exact-partition-patches-{DATE}',m)
    lower_d2=work/'lower-d2.jsonl'
    if k==2:
        start=work/'lower-start-d2.jsonl'
        merge(original,left,patch,start)
        merge(start,right,right_meta,lower_d2)
        base=lower_d2
    else:
        selected(root,m,work,n,root/f'cold-lowest-exact-aperture-patches-{DATE}')
        base=work/f'full-{m}.jsonl'
    w=root/f'd8-upper-exact-d2d4-patches-{DATE}'
    _,_,upper,_=prep(root,w,k,m)
    (matches,)=tuple(x for x in receipt['charts'] if x['level']==k)
    if unpacked_hash(upper)!=matches['by_mesh'][m-1]['patch_sha256']:
        raise ArithmeticError('Upper child is not a byte-identical accepted prior stock patch')
    pool={}
    for f in base,upper:
        for t in read(f):
            a,b=t['bounds']
            if SPAN[0]<=a<b<=SPAN[1]:
                if (a,b) in pool:
                    raise ArithmeticError('Unexpected duplicate accepted interval')
                pool[(a,b)]=t
    matches=exact_path(pool)
    if selected_rows_sink is not None:
        selected_rows_sink(matches)
    return dict(level=k,mesh=m,intervals=[u['bounds'] for u in matches],held_occupation=n,
                exact_uncompressed_old_rows_sha256=[unpacked_hash(f) for f in (base,upper)])


def run(root):
    b=(root/f'early-pole-native-d8-8to10-plan-{DATE}.json').read_bytes()
    c=(root/f'early-pole-native-d8-upper-exact-d2d4-reference-{DATE}.json').read_bytes()
    p=plan(root)
    if [h(b),h(c)]!=[LAST_810_PLAN_SHA,UPPER_OLD_SHA] or json.loads(b)['q'][1]!=SPAN[0]:
        raise ArithmeticError('Require frozen next-band geometry and older admitted exact upper patches')
    R=json.loads(c)
    C,S=read_card(root/f'early-pole-cell-endpoint-fine-d8-x05-state-{DATE}.json.gz')
    T,V=[stock(C,i,None,topology_only=True) for i in (1,2)]
    edges=T['edges']
    E=h(json.dumps(edges,separators=(',',':')).encode())
    if edges!=V['edges'] or E!=p['topology_sha256'] or SPAN[1]!=p['planned']['span'][0]:
        raise ArithmeticError('Exact original D8 radial geometry required')
    if not all(q in edges for q in SPAN):
        raise ArithmeticError('Unlike the previous interval, both final-gap endpoints must already be native.')
    i,j=map(edges.index,SPAN)
    ids=list(range(i,j))
    if not ids or j!=p['planned']['panel_indices'][0]:
        raise ArithmeticError('The new plan must adjoin, never overlap, the exact upper band')
    rows=[]
    for k in (2,4):
        with TemporaryDirectory() as d:
            rows.append([older(root,k,i,Path(d),R) for i in (1,2)])
    for A,B in rows:
        if A['intervals']!=B['intervals'] or A['held_occupation']!=B['held_occupation'] or A['held_occupation']!=json.loads(b)['held_occupation']:
            raise ArithmeticError('Older matched charts, geometries, and held occupation required')
    return dict(scope='Support geometry and verified older archive row addresses only. No D8 numerical result. Run neither mesh until the preceding 8–10 aperture is collected and accepted.',
                q=SPAN,D8_state_sha256=S,exact_original_d8_topology_sha256=E,
                D8_native_panel_ids=ids,D8_native_edges=edges[i:j+1],
                new_radial_counts=[k*len(ids) for k in (4,8)],
                older_complete_archive_paths=rows,
                input_sha256=[LAST_810_PLAN_SHA,UPPER_OLD_SHA])


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('root',type=Path)
    print(json.dumps(run(p.parse_args().root),indent=2,allow_nan=False))
