"""Archive completed weighted 8-to-10 D8 nodes without changing a byte of their receipts."""
import argparse
import gzip
import json
from pathlib import Path

from early_pole_native_d8_planned_upper_real import digest,wire

INDICES=tuple(range(120,150))
SCOPE="D8-8to10-weighted-only"


def expected_paths(mesh):
    if mesh not in (1,2):
        raise ValueError('Use mesh 1 or 2')
    return [f'upper-{j:03d}-{i:02d}.json' for j in INDICES for i in range(2**(mesh+1))]


def records(payload,mesh):
    rows=payload.splitlines(keepends=True)
    names=expected_paths(mesh)
    if len(rows)!=len(names) or any(not r.endswith(b'\n') for r in rows):
        raise ArithmeticError('Only full 8-to-10 node ledgers can be archived')
    meta=None
    for n,line in zip(names,rows,strict=True):
        h=json.loads(line)
        x=h['record']
        contract=x['contract']
        q=f"upper-{contract['panel']:03d}-{contract['node']:02d}.json"
        if (q!=n or h['sha256']!=digest(wire(x)) or wire(h)+b'\n'!=line
                or contract.get('exact_scope')!=SCOPE
                or contract['mesh']!=([4,6,10,18] if mesh==1 else [8,10,16,24])):
            raise ArithmeticError('Unexpected order, hash or mesh in 8-to-10 node file')
        k={l:v for l,v in contract.items() if l not in ('bounds','panel','node','q','weight')}
        if meta is None:
            meta=k
        elif k!=meta:
            raise ArithmeticError('Mixed method or state bundle cannot be archived')
        yield n,line


def pack(d,out,mesh):
    paths=sorted(d.glob('upper-*.json'))
    if [p.name for p in paths]!=expected_paths(mesh):
        raise ArithmeticError('All planned mesh nodes are required to pack')
    raw=b''.join(p.read_bytes() for p in paths)
    if [g for g,_ in records(raw,mesh)]!=[p.name for p in paths]:
        raise ArithmeticError('Archive ordering must close')
    blob=gzip.compress(raw,compresslevel=9,mtime=0)
    with out.open('xb') as f:
        f.write(blob)
    return dict(mesh=mesh,compressed_sha256=digest(blob),uncompressed_sha256=digest(raw),records=len(paths))


def unpack(src,d,mesh):
    raw=gzip.decompress(src.read_bytes())
    vals=list(records(raw,mesh))
    d.mkdir(parents=True,exist_ok=False)
    for n,b in vals:
        (d/n).write_bytes(b)
    return dict(mesh=mesh,compressed_sha256=digest(src.read_bytes()),uncompressed_sha256=digest(raw),records=len(vals))


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('mode',choices=('pack','unpack'))
    p.add_argument('source',type=Path)
    p.add_argument('dest',type=Path)
    p.add_argument('mesh',type=int,choices=(1,2))
    a=p.parse_args()
    print(json.dumps((pack if a.mode=='pack' else unpack)(a.source,a.dest,a.mesh),indent=2))
