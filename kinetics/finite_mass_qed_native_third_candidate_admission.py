"""Plan third candidate shards only after the complete paired fine result replays."""
import argparse
import gzip
from hashlib import sha256
import json
from pathlib import Path

from finite_mass_qed_native_third_transfer_azimuth_canary import data

D='2026-11-28'
ARCHIVE='third-transfer-bridge-0.jsonl.gz'
GEOM=f'native-third-transfer-geometry-workplan-{D}.json.gz'
PROXY_SHA='fc194be5568e34128c9255e0c1d9e058761a4ed88f939f29f1c34487ea2ac779'
POINTS={
    f'native-third-transfer-three-azimuth-p3-{D}.json':'71adda0d52de8044c1d71feb06abd6127811b167cef77330c7d4966831a36e56',
    f'native-third-transfer-three-azimuth-p329-{D}.json':'6e52a295a024c4c98131cd04b610f0e7dc0fec1d12f8acee459c2d90ce649e3e',
    f'native-third-crossing-neighbor-p222-{D}.json':'5676dc5b41763d1bf66eb7b8d72f1f2a9d71a127a560d52fe00c7ac64ba73572',
    f'native-third-crossing-neighbor-p223-{D}.json':'9cf9e5d19e3512ff8f4c9f58870ba6d3ae7db9585ca59e1cd242baf4a04a8b90',
}


def source(root):
    n,_=data(root/ARCHIVE)
    b=(root/GEOM).read_bytes()
    if sha256(b).hexdigest()!=PROXY_SHA:
        raise ArithmeticError('Use the exact previously verified third geometry workplan')
    old=json.loads(gzip.decompress(b))
    if old['output_azimuth']!=34 or old['raw_archive_sha256']!=n['archive_sha256']:
        raise ArithmeticError('Frozen native third geometry did not match the coarse support')
    r=[]
    for name,digest in POINTS.items():
        t=(root/name).read_bytes()
        if sha256(t).hexdigest()!=digest:
            raise ArithmeticError('An exact third arithmetic control changed')
        r.append(json.loads(t))
    if ([x['panel'] for x in r]!=[3,329,222,223] or
        [x.get('scalar_transfer_sign',x.get('strict_binary_kinematic_sign')) for x in r]!=[-1,1,-1,1] or
        any(x['archive_sha256']!=n['archive_sha256'] for x in r)):
        raise ArithmeticError('Each third side and both crossing neighbors must remain frozen')
    roster=old['matched_geometry_shards']
    ids=[i for x in roster for i in x['panels']]
    if len(roster)!=4 or [len(x['panels']) for x in roster]!=[84]*4 or sorted(ids)!=list(range(336)):
        raise ArithmeticError('Native third plan must include each exact panel once')
    return dict(archive=n['archive_sha256'],omega=n['w'],scalar_mass=n['m'],
                sign_layout=n['two_sign_panel_counts'],four_control_hashes=POINTS,
                geometry_proxy_archive_sha256=PROXY_SHA,groups=roster)


def run(root,fine_controls,fine_stored,fine_archives):
    r=fine_stored.read_bytes()
    q=json.loads(r)
    if q.get('accepted_candidate_pair') is not True:
        raise ArithmeticError('No launching third on an incomplete or rejected fine pair')
    # A real paired run and its exact evidence modules are a hard prerequisite.
    from finite_mass_qed_native_transfer_fine_candidate_join import check_candidate
    from finite_mass_qed_native_transfer_three_azimuth_full_receipt import run as fine_receipt
    check_candidate(q)
    if json.loads(json.dumps(fine_receipt(root,fine_controls,fine_archives),allow_nan=False))!=q:
        raise ArithmeticError('The complete accepted fine reference must replay independently')
    S=source(root)
    return dict(**S,authorized_scope=[.0015,.004],independent_fine_certificate_sha256=sha256(r).hexdigest(),
                grid='third',output_azimuth=34,observed_outer_meshes=[[4,8,8],[6,12,12]],
                scope='Prospective same-pole third candidate only. No third transport result and no replacement for the separate original past run.')


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    for k in ('root','fine_controls','fine_stored'):
        p.add_argument(k,type=Path)
    p.add_argument('fine_archives',type=Path,nargs=2)
    a=p.parse_args()
    print(json.dumps(run(**vars(a)),indent=2,allow_nan=False))
