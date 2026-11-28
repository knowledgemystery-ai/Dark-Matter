"""Explicitly distinct recovery route, not the missing historical admission implementation."""
import argparse
import fcntl
import json
from hashlib import sha256
from pathlib import Path

from finite_mass_qed_native_fine_archive_reclosure import grow
from finite_mass_qed_native_third_candidate_admission import source
from finite_mass_qed_native_third_candidate_shard import ARCHIVE, evaluate, load, pole, read

D='2026-11-28'
LEGACY='native-third-candidate-actual-admission-'+D+'.json'
FINE_AUDIT='aae1cdbc84fcb8b3a3af4f769bb1dc87607e5802339266f3ccc61391b9742529'
OLD_WORKER='869d75bc37c60fdcdcb91a03ce788d040a53ced44d9de461499c0aad4997f855'
BRANCH='third-N34-explicit-recovered-admission'


def h(b): return sha256(b).hexdigest()


def as_json(a):return (json.dumps(a,indent=2,allow_nan=False)+'\n').encode()


def proof(root,fine_ref,archives):
    audit=grow(root,root,fine_ref,archives)
    if h(as_json(audit))!=FINE_AUDIT:
        raise ArithmeticError('Exact independently published fine recovery contract required')
    r=(root/LEGACY).read_bytes()
    o=json.loads(r)
    v=dict(**source(root),authorized_scope=[.0015,.004],
           independent_fine_certificate_sha256=h(fine_ref.read_bytes()),
           grid='third',output_azimuth=34,observed_outer_meshes=[[4,8,8],[6,12,12]],
           scope='Prospective same-pole third candidate only. No third transport result and no replacement for the separate original past run.')
    if o!=v or as_json(v)!=r:
        raise ArithmeticError('No weaker or altered legacy recipe is permitted on the recovered route')
    bound=h(Path(evaluate.__code__.co_filename).read_bytes())
    if bound!=OLD_WORKER:
        raise ArithmeticError('Underlying frozen physics evaluator changed')
    return dict(scope='Explicit alternate admission; independent exact fine reclosure plus unchanged third geometry. No complete third result.',
                legacy_admission_sha256=h(r),new_fine_reclosure_sha256=FINE_AUDIT,
                immutable_evaluator_sha256=bound,branch=BRANCH,legacy_recipe=v)


def work(root,fine_ref,archives,admitted,scratch,order,shard,start,stop):
    p=proof(root,fine_ref,archives)
    b=admitted.read_bytes()
    if as_json(p)!=b:
        raise ArithmeticError('Use the signed recovered route receipt exactly')
    a=p['legacy_recipe']
    ids=a['groups'][shard]['panels']
    if not 0<=start<stop<=len(ids) or stop-start>8:
        raise ArithmeticError('Use a small immutable interval inside the original shard')
    d,c,_=load('third');m=d['checkpoints'][-1]['scalar_pole_over_T'];w,R=pole(c,'T',.0015)
    if (m,w)!=(a['scalar_mass'],a['omega']):
        raise ArithmeticError('The original exact held pole and scalar mass are required')
    archived=read(root/ARCHIVE)
    scratch.mkdir(exist_ok=True,parents=True)
    for i in ids[start:stop]:
        q=scratch/f'recovered-third-candidate-{order}-{i:03d}.json'
        with q.with_suffix('.lock').open('ab') as l:
            fcntl.flock(l,fcntl.LOCK_EX|fcntl.LOCK_NB)
            if q.exists():
                raise FileExistsError('Do not replace a previously accepted row')
            y=evaluate(i,d,c,w,R,m,archived[i]['limits'],a['observed_outer_meshes'][order-1])
            y.update(branch=BRANCH,legacy_admission_sha256=p['legacy_admission_sha256'],
                     recovered_admission_sha256=h(b),immutable_evaluator_sha256=OLD_WORKER,
                     recovery_worker_sha256=h(Path(__file__).read_bytes()),
                     fine_source_sha256=a['independent_fine_certificate_sha256'])
            u=q.with_suffix('.new')
            with u.open('xb') as f:
                f.write(as_json(y))
            u.rename(q)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('root',type=Path);p.add_argument('fine_ref',type=Path);p.add_argument('archives',type=Path,nargs=2)
    s=p.add_subparsers(dest='mode',required=True); s.add_parser('admit')
    w=s.add_parser('work')
    w.add_argument('admitted',type=Path);w.add_argument('scratch',type=Path)
    w.add_argument('order',type=int,choices=(1,2));w.add_argument('shard',type=int,choices=(0,1,2,3))
    w.add_argument('start',type=int);w.add_argument('stop',type=int)
    y=vars(p.parse_args());which=y.pop('mode')
    if which=='admit':print(as_json(proof(**y)).decode(),end='')
    else:work(**y)
