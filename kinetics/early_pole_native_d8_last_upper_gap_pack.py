"""Stage exact check-pointed final-gap nodes for a byte-preserving replay."""
import argparse
import gzip
import json
from pathlib import Path

from early_pole_native_d8_last_upper_gap_canary import PLAN_SHA
from early_pole_native_d8_planned_upper_real import digest,wire

INDICES=tuple(range(149,157))
MESHES={1:[4,6,10,18],2:[8,10,16,24]}


def expected(mesh):
    return [f'upper-{j:03d}-{i:02d}.json' for j in INDICES for i in range(MESHES[mesh][0])]


def records(payload,mesh):
    lines=payload.splitlines(keepends=True)
    names=expected(mesh)
    if len(lines)!=len(names) or any(not t.endswith(b'\n') for t in lines):
        raise ArithmeticError('Only a complete canonical final-gap archive can be restored')
    before=None
    for i,(n,b) in enumerate(zip(names,lines,strict=True)):
        row=json.loads(b)
        rec=row['record']
        c=rec['contract']
        if (n!=f"upper-{c['panel']:03d}-{c['node']:02d}.json"
                or row['sha256']!=digest(wire(rec)) or b!=wire(row)+b'\n'
                or c['exact_scope']!='D8-last-upper-gap-only'
                or c['plan_sha256']!=PLAN_SHA or c['mesh']!=MESHES[mesh]):
            raise ArithmeticError('Wrong panel, mesh, digest or scope in final-gap node')
        t={k:v for k,v in c.items() if k not in ('bounds','panel','node','q','weight')}
        if i and t!=before:
            raise ArithmeticError('A single frozen final-gap contract is mandatory')
        before=t
        yield n,b


def run(mode,source,destination,mesh):
    if mode=='pack':
        paths=sorted(source.glob('upper-*.json'))
        if [p.name for p in paths]!=expected(mesh):
            raise ArithmeticError('Expected exact final-gap ledger filenames before packing')
        raw=b''.join(p.read_bytes() for p in paths)
        rows=list(records(raw,mesh))
        archive=gzip.compress(raw,compresslevel=9,mtime=0)
        with destination.open('xb') as f:
            f.write(archive)
    elif mode=='unpack':
        archive=source.read_bytes()
        raw=gzip.decompress(archive)
        rows=list(records(raw,mesh))
        destination.mkdir(parents=True,exist_ok=False)
        for name,line in rows:
            (destination/name).write_bytes(line)
    else:
        raise ValueError('Expected pack or unpack')
    return dict(mesh=mesh,records=len(rows),uncompressed_sha256=digest(raw),
                compressed_sha256=digest(archive))


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('mode',choices=('pack','unpack'))
    p.add_argument('source',type=Path)
    p.add_argument('destination',type=Path)
    p.add_argument('mesh',type=int,choices=(1,2))
    print(json.dumps(run(**vars(p.parse_args())),indent=2))
