"""Exact checked byte custody for both complete lowest D8 mesh ledgers."""
import argparse
import gzip
from hashlib import sha256
import json
from pathlib import Path

from early_pole_native_d8_lowest_coarse_canary import PLAN,JOIN
from early_pole_native_d8_lowest_weighted_run import CANARY
from early_pole_native_d8_planned_upper_real import wire

PANELS=tuple(range(36))


def h(s):
    return sha256(s).hexdigest()


def names(mesh):
    return [f'upper-{j:03d}-{i:02d}.json' for j in PANELS for i in range(4*mesh)]


def check(payload,mesh):
    N=names(mesh)
    lines=payload.splitlines(keepends=True)
    if len(lines)!=len(N):
        raise ArithmeticError('A complete exact lowest mesh is mandatory')
    out=[]
    for v,b in zip(N,lines,strict=True):
        z=json.loads(b)
        r=z['record'];c=r['contract']
        if (wire(z)+b'\n'!=b or z['sha256']!=h(wire(r)) or
            v!=f"upper-{c['panel']:03d}-{c['node']:02d}.json" or c['mesh'][0]!=4*mesh or
            [c.get(k) for k in ('exact_scope','plan_sha256','canary_sha256','preceding_contiguous_scope_sha256')]
                !=['D8-lowest-weighted-only',PLAN,CANARY,JOIN]):
            raise ArithmeticError('Expected exact canonical node bytes and frozen lower scope in order')
        out.append((v,b))
    return out


def pack(source,destination,mesh):
    if sorted(p.name for p in source.glob('upper-*.json'))!=names(mesh):
        raise ArithmeticError('Refuse missing or extra lowest node ledger files')
    b=b''.join((source/f).read_bytes() for f in names(mesh))
    x=check(b,mesh)
    p=gzip.compress(b,mtime=0,compresslevel=9)
    with destination.open('xb') as g:
        g.write(p)
    if check(gzip.decompress(p),mesh)!=x:
        raise ArithmeticError('Exact lowest archive must restore all original bytes')
    return dict(mesh=mesh,nodes=len(x),archive_sha256=h(p),canonical_payload_sha256=h(b))


def unpack(source,destination,mesh):
    p=source.read_bytes()
    b=gzip.decompress(p)
    x=check(b,mesh)
    destination.mkdir(parents=True,exist_ok=False)
    for f,a in x:
        with (destination/f).open('xb') as g:
            g.write(a)
    return dict(mesh=mesh,nodes=len(x),archive_sha256=h(p),canonical_payload_sha256=h(b))


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('mode',choices=('pack','unpack'))
    for n in ('source','destination'):
        p.add_argument(n,type=Path)
    p.add_argument('mesh',type=int,choices=(1,2))
    a=vars(p.parse_args());m=a.pop('mode')
    print(json.dumps((pack if m=='pack' else unpack)(**a),indent=2))
